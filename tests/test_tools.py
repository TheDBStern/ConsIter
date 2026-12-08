import gzip
import os
import sys

import pytest

from consiter import tools

BOWTIE2_SUMMARY = """\
100000 reads; of these:
  100000 (100.00%) were paired; of these:
    3402 (3.40%) aligned concordantly 0 times
    95911 (95.91%) aligned concordantly exactly 1 time
    687 (0.69%) aligned concordantly >1 times
    ----
    3402 pairs aligned concordantly 0 times; of these:
      211 (6.20%) aligned discordantly 1 time
97.53% overall alignment rate
"""


def test_parse_alignment_rate():
    assert tools.parse_alignment_rate(BOWTIE2_SUMMARY) == pytest.approx(97.53)
    assert tools.parse_alignment_rate("100.00% overall alignment rate\n") == 100.0
    assert tools.parse_alignment_rate("0.00% overall alignment rate\n") == 0.0


def test_parse_alignment_rate_missing():
    with pytest.raises(ValueError, match="overall alignment rate"):
        tools.parse_alignment_rate("Error: reads file does not look like a FASTQ file\n")


def test_run_logs_command_and_output(tmp_path):
    log = tmp_path / "logs" / "step.log"
    tools.run([sys.executable, "-c", "print('hello')"], log)
    text = log.read_text()
    assert text.startswith("$ ")
    assert "hello" in text


def test_run_stdout_redirect(tmp_path):
    out = tmp_path / "out.txt"
    tools.run([sys.executable, "-c", "print('data')"], tmp_path / "step.log", stdout=out)
    assert out.read_text() == "data\n"


def test_run_failure_raises_with_log_tail(tmp_path):
    log = tmp_path / "step.log"
    code = "import sys; print('boom', file=sys.stderr); sys.exit(3)"
    with pytest.raises(tools.ToolError, match="status 3") as exc:
        tools.run([sys.executable, "-c", code], log)
    assert "boom" in str(exc.value)
    assert str(log) in str(exc.value)


def test_run_handles_spaces_in_paths(tmp_path):
    out = tmp_path / "dir with space" / "out.txt"
    out.parent.mkdir()
    tools.run([sys.executable, "-c", "print(1)"], out.parent / "a log.log", stdout=out)
    assert out.read_text() == "1\n"


def test_missing_programs():
    assert tools.missing_programs(["definitely-not-a-real-program-xyz"]) == [
        "definitely-not-a-real-program-xyz"
    ]
    assert tools.missing_programs([]) == []


def test_variant_filtration_uses_min_depth_and_no_sor(monkeypatch, tmp_path):
    calls = []
    monkeypatch.setattr(tools, "run", lambda cmd, log, stdout=None: calls.append(cmd))
    tools.variant_filtration(tmp_path / "r.fa", tmp_path / "in.vcf", tmp_path / "out.vcf", 7, 2,
                             tmp_path / "f.log")  # fmt: skip
    (cmd,) = calls
    exprs = [cmd[i + 1] for i, a in enumerate(cmd) if a == "--filter-expression"]
    assert "DP < 7" in exprs
    assert not any("SOR" in e for e in exprs)
    assert any("FS" in e for e in exprs)


SAMPLE_VCF = """\
##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
segA\t10\t.\tA\tG\t50\tPASS\tDP=20
segA\t20\t.\tC\tT\t50\t.\tDP=20
segA\t30\t.\tG\tGTA\t50\tPASS\tDP=20
segA\t40\t.\tACGT\tA\t50\t.\tDP=20
segA\t50\t.\tA\tT,G\t50\tPASS\tDP=20
segA\t60\t.\tA\tC\t10\tDP_filter\tDP=1
segA\t70\t.\tAT\tA\t10\tFS_filter\tDP=20
segA\t80\t.\tG\t.\t50\tPASS\tDP=20
"""


def test_count_variants_plain_vcf(tmp_path):
    vcf = tmp_path / "variants.vcf"
    vcf.write_text(SAMPLE_VCF)
    # Passing: 3 SNPs (pos 10, 20, 50) and 2 indels (pos 30 insertion, pos 40 deletion).
    # Ignored: filtered records (pos 60, 70) and non-variant record (pos 80).
    assert tools.count_variants(vcf) == tools.VariantCounts(snps=3, indels=2)


def test_count_variants_gzipped_vcf(tmp_path):
    vcf_gz = tmp_path / "variants.vcf.gz"
    with gzip.open(vcf_gz, "wt", encoding="utf-8") as fh:
        fh.write(SAMPLE_VCF)
    assert tools.count_variants(vcf_gz) == tools.VariantCounts(snps=3, indels=2)


@pytest.mark.parametrize(
    "text",
    [
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        "",
    ],
)
def test_count_variants_empty_vcf(tmp_path, text):
    vcf = tmp_path / "empty.vcf"
    vcf.write_text(text)
    assert tools.count_variants(vcf) == tools.VariantCounts(snps=0, indels=0)


OVERLAPPING_VCF = """\
##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
segA\t10\t.\tATG\tA\t50\tPASS\tDP=20
segA\t12\t.\tG\tC\t50\tPASS\tDP=20
segA\t13\t.\tT\tA\t50\tPASS\tDP=20
segA\t20\t.\tACG\tA\t10\tDP_filter\tDP=1
segA\t21\t.\tC\tT\t50\tPASS\tDP=20
segB\t10\t.\tA\tG\t50\tPASS\tDP=20
"""


def test_count_variants_skips_overlapping_records(tmp_path):
    vcf = tmp_path / "overlap.vcf"
    vcf.write_text(OVERLAPPING_VCF)
    # segA:10 ATG->A spans 10..12 (1 indel) -> segA:12 G->C is skipped.
    # segA:13 T->A is adjacent, not overlapping (1 SNP).
    # segA:20 ACG->A is filtered out, so it does not block segA:21 C->T (1 SNP).
    # segB:10 A->G is on a new contig (1 SNP).
    assert tools.count_variants(vcf) == tools.VariantCounts(snps=3, indels=1)


HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"


def _vcf(tmp_path, *records):
    vcf = tmp_path / "v.vcf"
    vcf.write_text(HEADER + "".join("\t".join(r) + "\n" for r in records))
    return vcf


def _rec(pos, ref, alt, flt="PASS", info="."):
    return ("segA", str(pos), ".", ref, alt, "50", flt, info)


# Each case was checked against GATK 4.6.2 FastaAlternateReferenceMaker and
# bcftools 1.25 consensus: (records, (gatk snps, indels), (bcftools snps, indels)).
TOOL_CASES = {
    "mnp": ([_rec(10, "AC", "GT")], (0, 0), (2, 0)),
    "mnp_one_base_changed": ([_rec(10, "AC", "AT")], (0, 0), (1, 0)),
    "complex": ([_rec(10, "ATG", "CT")], (0, 0), (0, 1)),
    "multiallelic_snp": ([_rec(10, "A", "T,G")], (1, 0), (1, 0)),
    "multiallelic_indel": ([_rec(10, "A", "AT,ATT")], (0, 0), (0, 1)),
    "mixed": ([_rec(10, "A", "G,AT")], (0, 0), (1, 0)),
    "spanning_deletion_first": ([_rec(10, "A", "*,G")], (1, 0), (1, 0)),
    "symbolic_deletion": ([_rec(10, "A", "<DEL>", info="END=12")], (0, 0), (0, 1)),
    "reference_block": ([_rec(10, "A", "<*>", info="END=12"), _rec(11, "C", "T")], (1, 0), (0, 0)),
    "filtered": ([_rec(10, "A", "G", flt="LowQual")], (0, 0), (1, 0)),
    "snp_then_insertion": ([_rec(10, "A", "G"), _rec(10, "A", "AT")], (1, 0), (1, 1)),
    "insertion_then_snp": ([_rec(10, "A", "AT"), _rec(10, "A", "G")], (0, 1), (0, 1)),
    "snp_then_deletion": ([_rec(10, "A", "G"), _rec(10, "ACG", "A")], (1, 0), (1, 1)),
    "deletion_then_deletion_at_last_base": (
        [_rec(10, "ACG", "A"), _rec(12, "GTT", "G")],
        (0, 1),
        (0, 2),
    ),
    "deletion_then_snp_at_last_base": ([_rec(10, "ACG", "A"), _rec(12, "G", "T")], (0, 1), (0, 1)),
    "unapplied_mnp_does_not_block": ([_rec(10, "AC", "GT"), _rec(11, "C", "T")], (1, 0), (2, 0)),
}


@pytest.mark.parametrize("case", TOOL_CASES)
def test_count_variants_follows_each_tool(tmp_path, case):
    records, gatk, bcftools = TOOL_CASES[case]
    vcf = _vcf(tmp_path, *records)
    assert tools.count_variants(vcf, "gatk") == tools.VariantCounts(*gatk)
    assert tools.count_variants(vcf, "bcftools") == tools.VariantCounts(*bcftools)


def test_count_variants_skips_unreadable_lines(tmp_path, caplog):
    vcf = tmp_path / "v.vcf"
    vcf.write_text(HEADER + "segA\t10\t.\tA\tG\t50\tPASS\t.\nsegA\t20\t.\tC\n")
    with caplog.at_level("WARNING", logger="consiter"):
        assert tools.count_variants(vcf) == tools.VariantCounts(snps=1, indels=0)
    assert "Skipping unreadable line 4" in caplog.text


def test_count_variants_reads_non_utf8_headers(tmp_path):
    vcf = tmp_path / "v.vcf"
    vcf.write_bytes(b"##sample=Jos\xe9\n" + HEADER.encode() + b"segA\t10\t.\tA\tG\t50\tPASS\t.\n")
    assert tools.count_variants(vcf) == tools.VariantCounts(snps=1, indels=0)


def test_count_variants_rejects_an_unknown_tool(tmp_path):
    with pytest.raises(ValueError, match="unknown consensus tool"):
        tools.count_variants(_vcf(tmp_path), "freebayes")


def test_bcftools_consensus_gates_on_the_call_depth(monkeypatch, tmp_path):
    calls = []
    monkeypatch.setattr(tools, "run", lambda cmd, log, stdout=None: calls.append(cmd))
    counted = []
    monkeypatch.setattr(
        tools, "count_variants", lambda vcf, tool: counted.append(tool) or tools.VariantCounts(4, 1)
    )
    counts = tools.bcftools_consensus(tmp_path / "r.fa", tmp_path / "in.bam", tmp_path / "out.fa",
                                      2, 1, tmp_path / "bcf.log")  # fmt: skip

    assert counts == tools.VariantCounts(snps=4, indels=1)
    assert counted == ["bcftools"]
    programs = [(cmd[0], cmd[1]) for cmd in calls]
    assert programs == [
        ("samtools", "faidx"), ("bcftools", "mpileup"), ("bcftools", "call"),
        ("bcftools", "norm"), ("bcftools", "view"), ("bcftools", "index"),
        ("bcftools", "consensus"),
    ]  # fmt: skip
    view = next(cmd for cmd in calls if cmd[1] == "view")
    assert "QUAL>=20 && INFO/DP>=2" in view
    assert "-V" not in view  # indels are applied unless --no-indel
    assert ["--ploidy", "1"] == [str(a) for a in next(c for c in calls if c[1] == "call")[2:4]]
    assert all(isinstance(cmd, list) for cmd in calls)  # argument lists, never a shell string


def test_bcftools_consensus_snps_only(monkeypatch, tmp_path):
    calls = []
    monkeypatch.setattr(tools, "run", lambda cmd, log, stdout=None: calls.append(cmd))
    monkeypatch.setattr(tools, "count_variants", lambda vcf, tool: tools.VariantCounts(2, 0))
    counts = tools.bcftools_consensus(tmp_path / "r.fa", tmp_path / "in.bam", tmp_path / "out.fa",
                                      5, 2, tmp_path / "bcf.log", snps_only=True)  # fmt: skip
    assert counts == tools.VariantCounts(snps=2, indels=0)
    view = next(cmd for cmd in calls if cmd[1] == "view")
    assert view[view.index("-V") + 1] == "indels"
    assert "--ploidy" not in next(cmd for cmd in calls if cmd[1] == "call")  # diploid by default


def test_bcftools_consensus_rejects_a_ploidy_it_cannot_set(tmp_path):
    with pytest.raises(ValueError, match="--ploidy 1 or 2"):
        tools.bcftools_consensus(tmp_path / "r.fa", tmp_path / "in.bam", tmp_path / "out.fa", 2, 3,
                                 tmp_path / "bcf.log")  # fmt: skip


MARKDUP_METRICS = """\
## METRICS CLASS\tpicard.sam.DuplicationMetrics
LIBRARY\tREAD_PAIRS_EXAMINED\tREAD_PAIR_DUPLICATES\tPERCENT_DUPLICATION\tESTIMATED_LIBRARY_SIZE
1\t39146\t38802\t0.991212\t175

## HISTOGRAM\tjava.lang.Double
BIN\tCoverageMult
1.0\t1.0
"""


def test_duplicate_fraction_parses_the_metrics(tmp_path):
    metrics = tmp_path / "m.txt"
    metrics.write_text(MARKDUP_METRICS)
    assert tools.duplicate_fraction(metrics) == pytest.approx(0.991212)


@pytest.mark.parametrize(
    "text",
    [
        "## METRICS CLASS\nLIBRARY\tPERCENT_DUPLICATION\n",  # an empty BAM: header, no row
        "LIBRARY\tPERCENT_DUPLICATION\n1\t\n",
        "LIBRARY\tREAD_PAIRS_EXAMINED\n1\t0\n",  # no such column
        "",
    ],
)
def test_duplicate_fraction_without_a_usable_value(tmp_path, text):
    metrics = tmp_path / "m.txt"
    metrics.write_text(text)
    assert tools.duplicate_fraction(metrics) is None


BEDGRAPH = "segA\t0\t4\t30\nsegA\t4\t10\t0\nsegB\t0\t10\t19\n"


def test_coverage_summary(monkeypatch, tmp_path):
    def fake_run(cmd, log, stdout=None):
        stdout.write_text(BEDGRAPH)

    monkeypatch.setattr(tools, "run", fake_run)
    bed = tmp_path / "lowcov.bed"
    cov = tools.coverage_summary(tmp_path / "in.bam", 20, bed, tmp_path / "cov.log")

    assert (cov.low_bases, cov.total_bases) == (16, 20)
    assert cov.breadth == pytest.approx(0.2)
    assert cov.masked_fraction == pytest.approx(0.8)
    assert cov.mean_depth == pytest.approx((4 * 30 + 10 * 19) / 20)
    assert bed.read_text() == "segA\t4\t10\nsegB\t0\t10\n"


def test_coverage_summary_of_an_empty_bam(monkeypatch, tmp_path):
    monkeypatch.setattr(tools, "run", lambda cmd, log, stdout=None: stdout.write_text(""))
    cov = tools.coverage_summary(tmp_path / "in.bam", 20, tmp_path / "b.bed", tmp_path / "c.log")
    assert (cov.breadth, cov.masked_fraction, cov.mean_depth) == (0.0, 0.0, 0.0)


def test_bowtie2_map_reports_downstream_failure(monkeypatch, tmp_path):
    # samtools sort dies (e.g. disk full); bowtie2 and samtools view then die of SIGPIPE.
    # The error must name samtools sort and show its message, not just bowtie2's.
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    (bin_dir / "bowtie2").write_text("#!/bin/sh\nyes '@SQ\tSN:x'\n")
    (bin_dir / "samtools").write_text(
        '#!/bin/sh\nif [ "$1" = sort ]; then echo "No space left on device" >&2; exit 1; fi\ncat\n'
    )
    for f in bin_dir.iterdir():
        f.chmod(0o755)
    monkeypatch.setenv("PATH", f"{bin_dir}:{os.environ['PATH']}")

    with pytest.raises(tools.ToolError) as exc:
        tools.bowtie2_map(
            tmp_path / "ref.fa", tmp_path / "R1.fq", tmp_path / "R2.fq", "S1", 1,
            tmp_path / "out.bam", tmp_path / "stats.txt", tmp_path / "map.log",
        )  # fmt: skip
    msg = str(exc.value)
    assert "samtools sort exited with status 1" in msg
    assert "No space left on device" in msg
