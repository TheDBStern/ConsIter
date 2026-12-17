"""IUPAC ambiguity codes for positions where the reads carry more than one base."""

from __future__ import annotations

from bisect import bisect_left
from collections.abc import Iterable
from pathlib import Path

IUPAC = {
    frozenset("AG"): "R",
    frozenset("CT"): "Y",
    frozenset("CG"): "S",
    frozenset("AT"): "W",
    frozenset("GT"): "K",
    frozenset("AC"): "M",
    frozenset("CGT"): "B",
    frozenset("AGT"): "D",
    frozenset("ACT"): "H",
    frozenset("ACG"): "V",
    frozenset("ACGT"): "N",
}

_EPSILON = 1e-9  # so that 3 of 10 reads passes a threshold of 0.3


def pileup_counts(ref_base: str, bases: str) -> dict[str, int]:
    """Count A, C, G and T in the read-bases column of a ``samtools mpileup`` line.

    ``.`` and ``,`` are matches to ``ref_base``. Read starts (``^`` and its mapping
    quality), read ends, indel sequences after a base, deletions (``*``, ``#``) and
    reference skips (``<``, ``>``) are not counted.
    """
    counts = dict.fromkeys("ACGT", 0)
    ref_base = ref_base.upper()
    i, n = 0, len(bases)
    while i < n:
        c = bases[i]
        if c == "^":
            i += 2
            continue
        if c in "+-":
            j = i + 1
            while j < n and bases[j].isdigit():
                j += 1
            i = j + int(bases[i + 1 : j] or 0)
            continue
        if c in ".,":
            c = ref_base
        c = c.upper()
        if c in counts:
            counts[c] += 1
        i += 1
    return counts


def ambiguity_code(counts: dict[str, int], min_freq: float) -> str | None:
    """The IUPAC code for the bases that each make up at least ``min_freq`` of
    ``counts``, or None if fewer than two bases do."""
    depth = sum(counts.values())
    if depth == 0:
        return None
    alleles = frozenset(b for b, k in counts.items() if k / depth >= min_freq - _EPSILON)
    return IUPAC[alleles] if len(alleles) > 1 else None


def ambiguous_sites(pileup: Iterable[str], min_freq: float) -> dict[str, dict[int, str]]:
    """Read ``samtools mpileup`` output and return ``{chrom: {0-based position: code}}``
    for the positions where more than one base reaches ``min_freq``."""
    sites: dict[str, dict[int, str]] = {}
    for line in pileup:
        fields = line.rstrip("\r\n").split("\t")
        if len(fields) < 5:
            continue
        chrom, pos, ref_base, _, bases = fields[:5]
        code = ambiguity_code(pileup_counts(ref_base, bases), min_freq)
        if code is not None:
            sites.setdefault(chrom, {})[int(pos) - 1] = code
    return sites


def apply_codes(src: Path, dest: Path, sites: dict[str, dict[int, str]]) -> int:
    """Copy the FASTA ``src`` to ``dest``, writing the codes in ``sites`` over its bases.

    Only A, C, G and T are replaced, so masked (``N``) bases stay masked; a lowercase
    base gets a lowercase code. Returns the number of bases replaced.
    """
    replaced = 0
    with open(src, encoding="utf-8") as fin, open(dest, "w", encoding="utf-8") as fout:
        codes: dict[int, str] = {}
        positions: list[int] = []
        offset = 0
        for line in fin:
            if line.startswith(">"):
                codes = sites.get(line[1:].split()[0], {})
                positions = sorted(codes)
                offset = 0
                fout.write(line)
                continue
            seq = line.rstrip("\r\n")
            end = offset + len(seq)
            first = bisect_left(positions, offset)
            if first < len(positions) and positions[first] < end:
                chars = list(seq)
                for pos in positions[first : bisect_left(positions, end)]:
                    base = chars[pos - offset]
                    if base.upper() in "ACGT":
                        code = codes[pos]
                        chars[pos - offset] = code.lower() if base.islower() else code
                        replaced += 1
                fout.write("".join(chars) + line[len(seq) :])
            else:
                fout.write(line)
            offset = end
    return replaced
