import pytest

from consiter.ambiguity import ambiguity_code, ambiguous_sites, apply_codes, pileup_counts


def test_pileup_counts_matches_and_mismatches():
    assert pileup_counts("a", "..,,AaGt") == {"A": 6, "C": 0, "G": 1, "T": 1}


def test_pileup_counts_skips_read_marks_indels_and_deletions():
    # ^ is followed by a mapping quality that may look like a base or an indel sign;
    # +2CC / -10... are inserted and deleted sequences, not bases at this position.
    bases = "^G.^+,$.+2CC,-10ACGTACGTAC*#><T$"
    assert pileup_counts("A", bases) == {"A": 4, "C": 0, "G": 0, "T": 1}


def test_pileup_counts_of_an_uncovered_position():
    assert pileup_counts("A", "*") == {"A": 0, "C": 0, "G": 0, "T": 0}
    assert pileup_counts("A", "") == {"A": 0, "C": 0, "G": 0, "T": 0}


@pytest.mark.parametrize(
    ("counts", "min_freq", "code"),
    [
        ({"A": 7, "G": 3}, 0.2, "R"),
        ({"A": 7, "G": 3}, 0.3, "R"),  # exactly at the threshold
        ({"A": 7, "G": 3}, 0.31, None),
        ({"C": 9, "T": 1}, 0.2, None),
        ({"A": 4, "C": 3, "T": 3}, 0.25, "H"),
        ({"A": 1, "C": 1, "G": 1, "T": 1}, 0.25, "N"),
        ({"A": 10}, 0.1, None),
        ({}, 0.2, None),
    ],
)
def test_ambiguity_code(counts, min_freq, code):
    counts = {**dict.fromkeys("ACGT", 0), **counts}
    assert ambiguity_code(counts, min_freq) == code


def test_ambiguous_sites_uses_zero_based_positions():
    pileup = [
        "seg1\t5\tC\t10\t.......TTT\tIIIIIIIIII\n",
        "seg1\t6\tA\t10\t..........\tIIIIIIIIII\n",
        "seg2\t1\tG\t4\t..aa\tIIII\n",
        "seg2\t2\tG\t0\t*\t*\n",
    ]
    assert ambiguous_sites(pileup, 0.2) == {"seg1": {4: "Y"}, "seg2": {0: "R"}}


def test_apply_codes_across_wrapped_lines(tmp_path):
    src = tmp_path / "in.fa"
    src.write_text(">seg1 desc\nACGT\nacgT\nNNAA\n>seg2\nGGGG\n>seg3\nTTTT\n")
    sites = {"seg1": {0: "R", 4: "R", 7: "K", 8: "R", 11: "W"}, "seg2": {3: "S"}}
    dest = tmp_path / "out.fa"
    # position 8 is masked (N) and stays masked
    assert apply_codes(src, dest, sites) == 5
    assert dest.read_text() == ">seg1 desc\nRCGT\nrcgK\nNNAW\n>seg2\nGGGS\n>seg3\nTTTT\n"


def test_apply_codes_without_sites_copies_the_file(tmp_path):
    src = tmp_path / "in.fa"
    src.write_text(">seg1\nACGT\n")
    dest = tmp_path / "out.fa"
    assert apply_codes(src, dest, {}) == 0
    assert dest.read_text() == src.read_text()
