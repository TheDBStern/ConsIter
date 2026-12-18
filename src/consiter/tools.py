"""Thin wrappers around the external programs used by the pipeline."""

from __future__ import annotations

import gzip
import logging
import re
import shlex
import shutil
import subprocess
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

from consiter.ambiguity import ambiguous_sites
from consiter.fasta import low_coverage_intervals

logger = logging.getLogger("consiter")

REQUIRED_PROGRAMS = ("bowtie2", "bowtie2-build", "samtools", "gatk", "bedtools")
# Only needed for --caller bcftools, so it is checked for separately.
BCFTOOLS_PROGRAMS = (*REQUIRED_PROGRAMS, "bcftools")

# GATK's suggested hard filters for germline SNPs, minus SOR: SOR also penalises
# overall strand imbalance, which is expected at contig ends and amplicon edges.
# FS still catches allele-specific strand bias. Depth is filtered separately.
VARIANT_FILTERS = {
    "QD_filter": "QD < 2.0",
    "FS_filter": "FS > 60.0",
    "MQ_filter": "MQ < 20.0",
    "ReadPosRankSum_filter": "ReadPosRankSum < -8.0",
}


class ToolError(RuntimeError):
    """An external program exited with a non-zero status."""


@dataclass(frozen=True)
class VariantCounts:
    """Changes applied to the reference in one consensus round.

    ``snps`` counts substituted bases (a multi-base substitution counts once per
    changed base); ``indels`` counts records that change the sequence length.
    """

    snps: int
    indels: int


def _is_symbolic(allele: str) -> bool:
    """htsjdk's rule for a symbolic allele: ``<ID>``, a breakend, or a single breakend."""
    return len(allele) > 1 and (
        allele[0] in "<." or allele[-1] in ">." or "[" in allele or "]" in allele
    )


@dataclass(frozen=True)
class _Record:
    chrom: str
    pos: int
    ref: str
    alts: list[str]
    filtered: bool
    end: int | None  # INFO/END, which sets the span of a symbolic allele


def _vcf_records(vcf: Path):
    """Yield each record of a plain or gzipped VCF.

    Lines that cannot be parsed are skipped with a warning: the counts are a log
    statistic, and a bad line should not fail an iteration whose consensus is built.
    """
    with open(vcf, "rb") as fh:
        gzipped = fh.read(2) == b"\x1f\x8b"
    opener = gzip.open if gzipped else open
    with opener(vcf, "rt", encoding="utf-8", errors="replace") as fh:
        for n, line in enumerate(fh, 1):
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            try:
                if len(fields) < 8:
                    raise ValueError(f"{len(fields)} fields")
                pos = int(fields[1])
                end = next(
                    (int(kv[4:]) for kv in fields[7].split(";") if kv.startswith("END=")), None
                )
            except ValueError as err:
                logger.warning("Skipping unreadable line %d of %s (%s)", n, vcf, err)
                continue
            alt = fields[4]
            yield _Record(
                chrom=fields[0],
                pos=pos,
                ref=fields[3],
                alts=[] if alt in (".", "") else alt.split(","),
                filtered=fields[6] not in ("PASS", "."),
                end=end,
            )


def _gatk_replacement(ref: str, alts: list[str]) -> str | None:
    """What FastaAlternateReferenceMaker writes in place of ``ref``, or None if it skips the record.

    FARM applies only htsjdk SNPs (every allele one base; it writes the first ALT that
    is neither symbolic nor ``*``) and biallelic simple indels (one allele a single
    base, first bases equal). MNPs, complex and mixed records are left unapplied.
    """
    kinds = set()
    for alt in alts:
        if _is_symbolic(alt):
            kinds.add("symbolic")
        elif len(alt) == len(ref):
            kinds.add("snp" if len(alt) == 1 else "mnp")
        else:
            kinds.add("indel")
    if kinds == {"snp"}:
        # A record whose only ALT is "*" makes FARM fail, so it never needs counting.
        return next((a for a in alts if a != "*"), None)
    if kinds == {"indel"} and len(alts) == 1:
        alt = alts[0]
        if alt[0] == ref[0] and 1 in (len(ref), len(alt)):
            return alt
    return None


def _gatk_applied(records):
    """FARM walks the reference: it skips filtered records, applies the first record it
    can at a position, and skips every position a deletion removed."""
    last_chrom: str | None = None
    last_end = 0
    for rec in records:
        if rec.filtered:
            continue
        new = _gatk_replacement(rec.ref, rec.alts)
        if new is None or (rec.chrom == last_chrom and rec.pos <= last_end):
            continue
        last_chrom, last_end = rec.chrom, rec.pos + len(rec.ref) - 1
        yield rec.chrom, rec.pos, len(rec.ref), rec.ref, new


def _htslib_indel(ref: str, alt: str) -> tuple[bool, int]:
    """Whether htslib's ``bcf_set_variant_type`` calls REF>ALT an indel, and its ``var->n``.

    Only what ``bcftools consensus`` needs for its overlap rule: symbolic alleles,
    breakends and ``*`` are not indels.
    """
    if alt == "*" or alt[0] in "<[]" or (len(ref) == 1 and len(alt) == 1):
        return False, 0
    up_ref, up_alt = ref.upper(), alt.upper()
    r = a = 0
    while r < len(up_ref) and a < len(up_alt) and up_ref[r] == up_alt[a]:
        r += 1
        a += 1
    if r == len(up_ref) or a == len(up_alt):  # one allele is a prefix of the other
        if r == len(up_ref) and a == len(up_alt):
            return False, 0
        return not (a < len(up_alt) and up_alt[-1] in "[]"), len(alt) - len(ref)
    re, ae = len(up_ref) - 1, len(up_alt) - 1
    if up_alt[ae] in "[]":
        return False, 0
    while re > r and ae > a and up_ref[re] == up_alt[ae]:
        re -= 1
        ae -= 1
    if ae == a:
        if re == r:
            return False, 1  # SNP
        return up_ref[re] == up_alt[ae], -(re - r)
    if re == r:
        return up_ref[re] == up_alt[ae], ae - a
    return False, 0  # MNP or other


def _bcftools_applied(records):
    """``bcftools consensus`` (1.25, no ``-s``) applies the first ALT of every record,
    whatever its FILTER, writing ``*`` literally and ``<DEL>`` over its END. A record
    that starts inside the last applied one is skipped, except an indel (by htslib's
    classification) whose padding base is the last base of the previous record, unless
    the previous record was an insertion. ``<*>``/``<NON_REF>`` blocks apply nothing
    but keep later records out of their span."""
    chrom: str | None = None
    frozen = 0  # last reference position written
    prev_insertion = False
    for rec in records:
        if not rec.alts:
            continue
        alt = rec.alts[0]
        symbol = alt.upper() if alt.startswith("<") else None
        if symbol not in (None, "<DEL>", "<*>", "<NON_REF>"):
            continue  # bcftools consensus exits with an error on other symbolic alleles
        ref_len = rec.end - rec.pos + 1 if symbol and rec.end is not None else len(rec.ref)
        if rec.chrom != chrom:
            chrom, frozen = rec.chrom, 0
        if rec.pos <= frozen:
            if symbol == "<DEL>":
                trim_beg, var_len = True, 1 - ref_len
            else:
                is_indel, var_len = _htslib_indel(rec.ref, alt)
                trim_beg = is_indel and rec.ref[0] == alt[0]
            if rec.pos < frozen or not trim_beg or var_len == 0 or prev_insertion:
                continue
        if symbol in ("<*>", "<NON_REF>"):
            frozen = max(frozen, rec.pos + ref_len - 1)
            continue
        new = rec.ref[0] if symbol == "<DEL>" else alt
        prev_insertion = len(new) > ref_len
        frozen = rec.pos + ref_len - 1
        yield rec.chrom, rec.pos, ref_len, rec.ref, new


def applied_records(vcf: Path, tool: str = "gatk"):
    """Yield ``(chrom, pos, ref_len, ref, new)`` for each record ``tool`` applies from ``vcf``.

    ``tool`` is ``"gatk"`` (FastaAlternateReferenceMaker) or ``"bcftools"`` (``bcftools
    consensus``). The rules mirror GATK 4.6.2 and bcftools 1.25 and were checked
    against both on edge cases (overlaps, duplicate positions, MNPs, complex,
    multi-allelic, filtered, ``*`` and symbolic records). The VCF must be sorted, as
    both tools require.
    """
    if tool == "gatk":
        return _gatk_applied(_vcf_records(vcf))
    if tool == "bcftools":
        return _bcftools_applied(_vcf_records(vcf))
    raise ValueError(f"unknown consensus tool: {tool}")


def count_variants(vcf: Path, tool: str = "gatk") -> VariantCounts:
    """Count the SNPs and indels that ``tool`` applies when it builds a consensus from ``vcf``."""
    snps = indels = 0
    for _, _, ref_len, ref, new in applied_records(vcf, tool):
        if len(new) != ref_len:
            indels += 1
        else:
            snps += sum(a != b for a, b in zip(ref.upper(), new.upper(), strict=False))
    return VariantCounts(snps=snps, indels=indels)


def missing_programs(programs: Sequence[str] = REQUIRED_PROGRAMS) -> list[str]:
    """Return the programs that are not on ``PATH``."""
    return [p for p in programs if shutil.which(p) is None]


def _tail(path: Path, n: int = 20) -> str:
    try:
        lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return ""
    return "\n".join(lines[-n:])


def _fail(cmd: Sequence[str], returncode: int, log: Path) -> ToolError:
    return ToolError(
        f"{Path(cmd[0]).name} exited with status {returncode}; full log: {log}\n{_tail(log)}"
    )


def run(cmd: Sequence[str], log: Path, stdout: Path | None = None) -> None:
    """Run ``cmd``, logging stderr (and stdout unless redirected to ``stdout``) to ``log``."""
    cmd = [str(c) for c in cmd]
    log.parent.mkdir(parents=True, exist_ok=True)
    with open(log, "w", encoding="utf-8") as lf:
        lf.write(f"$ {shlex.join(cmd)}\n")
        lf.flush()
        if stdout is None:
            proc = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT)
        else:
            with open(stdout, "wb") as out:
                proc = subprocess.run(cmd, stdout=out, stderr=lf)
    if proc.returncode != 0:
        raise _fail(cmd, proc.returncode, log)


def _gatk(tool: str, xmx: int, *args: object) -> list[str]:
    return ["gatk", "--java-options", f"-Xmx{xmx}g", tool, *map(str, args)]


def parse_alignment_rate(bowtie2_stderr: str) -> float:
    """Extract the overall alignment rate (percent) from bowtie2's summary."""
    m = re.search(r"([\d.]+)% overall alignment rate", bowtie2_stderr)
    if m is None:
        raise ValueError("bowtie2 output has no 'overall alignment rate' line")
    return float(m.group(1))


def bowtie2_build(ref: Path, log: Path) -> None:
    """Build a bowtie2 index next to ``ref`` (prefix = ``ref``)."""
    run(["bowtie2-build", "--quiet", ref, ref], log)


def bowtie2_map(
    index: Path,
    left: Path,
    right: Path,
    sample: str,
    threads: int,
    out_bam: Path,
    stats: Path,
    log: Path,
    *,
    preset: Sequence[str] = ("--sensitive-local",),
    min_mapq: int = 20,
    proper_pair: bool = True,
) -> float:
    """Map paired reads, keep properly paired MAPQ>=``min_mapq`` reads, sort to ``out_bam``.

    ``preset`` holds the bowtie2 alignment options. bowtie2's summary is written to
    ``stats`` and the overall alignment rate is returned.
    """
    bt2 = [
        "bowtie2", "-p", threads, "--no-unal", *preset,
        "--rg-id", sample, "--rg", f"SM:{sample}", "--rg", "LB:1", "--rg", "PU:1",
        "--rg", "PL:illumina",
        "-x", index, "-1", left, "-2", right,
    ]  # fmt: skip
    view = ["samtools", "view", "-u", *(["-f", "0x2"] if proper_pair else []),
            "-q", str(min_mapq), "-"]  # fmt: skip
    sort = ["samtools", "sort", "-@", threads, "-o", out_bam, "-"]
    cmds = [[str(c) for c in cmd] for cmd in (bt2, view, sort)]

    log.parent.mkdir(parents=True, exist_ok=True)
    with open(stats, "w", encoding="utf-8") as st, open(log, "w", encoding="utf-8") as lf:
        lf.write("$ " + " | ".join(shlex.join(c) for c in cmds) + "\n")
        lf.flush()
        p1 = subprocess.Popen(cmds[0], stdout=subprocess.PIPE, stderr=st)
        p2 = subprocess.Popen(cmds[1], stdin=p1.stdout, stdout=subprocess.PIPE, stderr=lf)
        p1.stdout.close()  # so bowtie2 gets SIGPIPE if samtools dies
        p3 = subprocess.Popen(cmds[2], stdin=p2.stdout, stderr=lf)
        p2.stdout.close()
        p3.wait()
        p2.wait()
        p1.wait()
    # A failure downstream makes upstream stages die of SIGPIPE, so report every
    # failed stage and every relevant log rather than just the first one.
    failed = [
        (cmd, proc, stats if proc is p1 else log)
        for cmd, proc in zip(cmds, (p1, p2, p3), strict=True)
        if proc.returncode != 0
    ]
    if failed:
        msg = "\n".join(
            f"{' '.join(cmd[:2])} exited with status {p.returncode}" for cmd, p, _ in failed
        )
        for path in dict.fromkeys(path for _, _, path in failed):
            msg += f"\n--- {path} ---\n{_tail(path)}"
        raise ToolError(msg)
    return parse_alignment_rate(stats.read_text(encoding="utf-8"))


def index_bam(bam: Path, log: Path) -> None:
    """Index ``bam`` as ``<stem>.bai``, the name MarkDuplicates' ``--CREATE_INDEX`` writes."""
    run(["samtools", "index", "-o", bam.with_suffix(".bai"), bam], log)


def duplicate_fraction(metrics: Path) -> float | None:
    """``PERCENT_DUPLICATION`` from a MarkDuplicates metrics file.

    ``None`` when the file carries no usable value, as it does for an empty BAM.
    """
    with open(metrics, encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith("LIBRARY\t"):
                continue
            keys = line.rstrip("\n").split("\t")
            values = next(fh, "").rstrip("\n").split("\t")
            try:
                return float(dict(zip(keys, values, strict=False))["PERCENT_DUPLICATION"])
            except (KeyError, ValueError):
                return None
    return None


def mark_duplicates(in_bam: Path, out_bam: Path, metrics: Path, xmx: int, log: Path) -> None:
    """Remove duplicate reads and index the result (``<out_bam stem>.bai``)."""
    run(
        _gatk(
            "MarkDuplicates",
            xmx,
            "-I",
            in_bam,
            "-O",
            out_bam,
            "-M",
            metrics,
            "--REMOVE_DUPLICATES",
            "true",
            "--CREATE_INDEX",
            "true",
            "--VALIDATION_STRINGENCY",
            "LENIENT",
            "--USE_JDK_DEFLATER",
            "true",
            "--USE_JDK_INFLATER",
            "true",
        ),  # fmt: skip
        log,
    )


def prepare_reference(ref: Path, log: Path) -> None:
    """Create the ``.fai`` and ``.dict`` files GATK needs for ``ref``."""
    run(["samtools", "faidx", ref], log.with_suffix(".faidx.log"))
    run(["samtools", "dict", "-o", ref.with_suffix(".dict"), ref], log.with_suffix(".dict.log"))


def haplotype_caller(ref: Path, bam: Path, vcf: Path, ploidy: int, xmx: int, log: Path) -> None:
    run(
        _gatk(
            "HaplotypeCaller",
            xmx,
            "--use-jdk-deflater",
            "--use-jdk-inflater",
            "-R",
            ref,
            "-I",
            bam,
            "-O",
            vcf,
            "--min-base-quality-score",
            20,
            "-ploidy",
            ploidy,
        ),  # fmt: skip
        log,
    )


def variant_filtration(
    ref: Path, vcf: Path, out_vcf: Path, min_depth: int, xmx: int, log: Path
) -> None:
    """Flag variants failing ``VARIANT_FILTERS`` or with depth below ``min_depth``."""
    filters = []
    for name, expr in {"DP_filter": f"DP < {min_depth}", **VARIANT_FILTERS}.items():
        filters += ["--filter-name", name, "--filter-expression", expr]
    run(_gatk("VariantFiltration", xmx, "-R", ref, "-V", vcf, "-O", out_vcf, *filters), log)


def select_snps(ref: Path, vcf: Path, out_vcf: Path, xmx: int, log: Path) -> None:
    run(
        _gatk(
            "SelectVariants",
            xmx,
            "--use-jdk-deflater",
            "--use-jdk-inflater",
            "-R",
            ref,
            "-V",
            vcf,
            "--select-type-to-include",
            "SNP",
            "-O",
            out_vcf,
        ),  # fmt: skip
        log,
    )


def alternate_reference(ref: Path, vcf: Path, out_fasta: Path, xmx: int, log: Path) -> None:
    """Apply the (unfiltered) variants in ``vcf`` to ``ref``."""
    run(_gatk("FastaAlternateReferenceMaker", xmx, "-R", ref, "-V", vcf, "-O", out_fasta), log)


def _bcftools_ploidy(ploidy: int) -> list[str]:
    """``bcftools call``'s ploidy options: it takes presets, not an arbitrary number."""
    if ploidy == 1:
        return ["--ploidy", "1"]
    if ploidy == 2:
        return []  # bcftools calls diploid by default
    raise ValueError(f"the bcftools caller supports --ploidy 1 or 2 (got {ploidy})")


def bcftools_consensus(
    ref: Path,
    bam: Path,
    out_fasta: Path,
    min_depth: int,
    ploidy: int,
    log: Path,
    *,
    snps_only: bool = False,
) -> VariantCounts:
    """Call variants from the pileup and apply the passing ones to ``ref``.

    A pileup alternative to ``haplotype_caller`` + ``variant_filtration`` +
    ``alternate_reference``; ``min_depth`` is the depth a variant needs to be applied,
    as GATK's ``DP_filter`` is there. Intermediate files are written beside
    ``out_fasta``, so ``--keep-tmp`` exposes the calls.
    """
    ploidy_args = _bcftools_ploidy(ploidy)  # before any work, so a bad ploidy fails fast
    run(["samtools", "faidx", ref], log.with_suffix(".faidx.log"))
    pileup = out_fasta.with_suffix(".pileup.bcf")
    run(
        ["bcftools", "mpileup", "-f", ref, "-a", "AD,DP", "-q", 20, "-Q", 20,
         "-d", 1000000, "-Ob", "-o", pileup, bam],
        log.with_suffix(".mpileup.log"),
    )  # fmt: skip
    calls = out_fasta.with_suffix(".calls.bcf")
    run(["bcftools", "call", *ploidy_args, "-mv", "-Ob", "-o", calls, pileup],
        log.with_suffix(".call.log"))  # fmt: skip
    normed = out_fasta.with_suffix(".norm.bcf")
    run(["bcftools", "norm", "-f", ref, "-Ob", "-o", normed, calls], log.with_suffix(".norm.log"))
    passing = out_fasta.with_suffix(".pass.vcf.gz")
    run(
        ["bcftools", "view", "-i", f"QUAL>=20 && INFO/DP>={min_depth}",
         *(["-V", "indels"] if snps_only else []), "-Oz", "-o", passing, normed],
        log.with_suffix(".view.log"),
    )  # fmt: skip
    run(["bcftools", "index", passing], log.with_suffix(".index.log"))
    run(["bcftools", "consensus", "-f", ref, "-o", out_fasta, passing],
        log.with_suffix(".consensus.log"))  # fmt: skip
    return count_variants(passing, "bcftools")


@dataclass(frozen=True)
class Coverage:
    """Depth of one BAM over the reference it was mapped to."""

    low_bases: int
    """Bases covered by fewer than ``min_cov`` reads: what masking would replace with N."""
    total_bases: int
    mean_depth: float

    @property
    def breadth(self) -> float:
        """Fraction of the reference covered at least ``min_cov`` deep."""
        return 1 - self.low_bases / self.total_bases if self.total_bases else 0.0

    @property
    def masked_fraction(self) -> float:
        return self.low_bases / self.total_bases if self.total_bases else 0.0


def coverage_summary(bam: Path, min_cov: int, out_bed: Path, log: Path) -> Coverage:
    """Summarise depth, writing the intervals below ``min_cov`` to ``out_bed``.

    The BED is what ``mask_fasta`` masks, so one pass of ``bedtools genomecov`` serves
    both the statistics reported for an iteration and the masking of the final one.
    """
    bedgraph = out_bed.with_suffix(".bedgraph")
    run(
        ["bedtools", "genomecov", "-ibam", bam, "-bga"], log.with_suffix(".genomecov.log"), bedgraph
    )
    low = 0
    with open(bedgraph, encoding="utf-8") as fin, open(out_bed, "w", encoding="utf-8") as fout:
        for line in low_coverage_intervals(fin, min_cov):
            _, start, end = line.split("\t")
            low += int(end) - int(start)
            fout.write(line)
    total, depth_sum = 0, 0.0
    with open(bedgraph, encoding="utf-8") as fin:
        for line in fin:
            _, start, end, depth = line.split("\t")[:4]
            span = int(end) - int(start)
            total += span
            depth_sum += float(depth) * span
    return Coverage(low, total, depth_sum / total if total else 0.0)


def mask_fasta(ref: Path, bed: Path, out_fasta: Path, log: Path) -> None:
    """Write ``ref`` to ``out_fasta`` with the bases in ``bed`` replaced by N."""
    run(
        ["bedtools", "maskfasta", "-fi", ref, "-bed", bed, "-fo", out_fasta],
        log.with_suffix(".maskfasta.log"),
    )


def pileup_ambiguous_sites(
    ref: Path,
    bam: Path,
    min_freq: float,
    min_depth: int,
    log: Path,
    *,
    min_mapq: int = 20,
    min_baseq: int = 20,
) -> dict[str, dict[int, str]]:
    """Find the positions of ``ref`` where more than one base reaches ``min_freq`` of
    the reads in ``bam``, as ``{chrom: {0-based position: IUPAC code}}``.

    A position needs ``min_depth`` bases that pass the quality filters to get a code;
    reads with a deletion there count towards the frequencies' denominator.

    Bases are counted by ``samtools mpileup`` without BAQ (which lowers base qualities
    near indels) or a depth cap. Its output is parsed as it streams, since at high
    depth it would be far larger than the BAM.
    """
    run(["samtools", "faidx", ref], log.with_suffix(".faidx.log"))
    cmd = [
        "samtools", "mpileup", "-f", ref, "-B", "-d", "0",
        "-q", min_mapq, "-Q", min_baseq, bam,
    ]  # fmt: skip
    cmd = [str(c) for c in cmd]
    log.parent.mkdir(parents=True, exist_ok=True)
    with open(log, "w", encoding="utf-8") as lf:
        lf.write(f"$ {shlex.join(cmd)}\n")
        lf.flush()
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=lf, text=True)
        try:
            sites = ambiguous_sites(proc.stdout, min_freq, min_depth)
        finally:
            proc.stdout.close()
            proc.wait()
    if proc.returncode != 0:
        raise _fail(cmd, proc.returncode, log)
    return sites
