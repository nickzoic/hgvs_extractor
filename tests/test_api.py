"""Tests of the public API and of behaviour not covered by the specification examples."""

import os
import random
from unittest import mock

import pytest
from hgvs_apply import apply_nucleotide, opcodes_from_ops

import hgvs_extractor
import hgvs_extractor.extractor
from hgvs_extractor import (
    TooManyVariationsException,
    extract_variant_string,
    extract_variants,
    reverse_complement,
    translate,
)

# the compiled module (see setup.py) can't be measured by coverage, and calls between its functions
# bypass the module's namespace, so tests that spy on those are skipped for it
COMPILED = hgvs_extractor.extractor.__file__.endswith((".so", ".pyd"))


@pytest.mark.parametrize(
    "prefix,ref,alt,options,expected",
    [
        # no change
        ("g.", "GATTACA", "GATTACA", {}, "g.="),
        ("p.", "ATGGATTAA", "ATGGATTAA", {}, "p.="),
        # input: any case, RNA or DNA; output follows the prefix
        ("g.", "gattaca", "gatgaca", {}, "g.4T>G"),
        ("g.", "GAUUACA", "GAUGACA", {}, "g.4T>G"),
        ("r.", "GATTACA", "GATGACA", {}, "r.4u>g"),
        # a prefix may include the reference sequence
        ("NM_004006.2:c.", "AGAAGTAGAGG", "AGAAGTTAGAGG", {"offset": 14}, "NM_004006.2:c.20dup"),
        # c. numbering has no position 0
        ("c.", "CCCATG", "CCCGTG", {"offset": -4}, "c.1A>G"),
        ("c.", "CCCATG", "CCGATG", {"offset": -4}, "c.-1C>G"),
        # several changes
        ("g.", "GATTACA", "GTTTAGA", {}, "g.[2A>T;6C>G]"),
        ("g.", "GATTACA", "GTGTAACA", {"minus_strand": True}, "g.[3dup;5_6delinsCA]"),
        # two changes one nucleotide apart: delins only when they affect one codon
        ("c.", "ATGGCTTAA", "ATGACATAA", {}, "c.4_6delinsACA"),
        ("c.", "ATGGCTTAA", "ATGACATAA", {"merge_one_nt": "never"}, "c.[4G>A;6T>A]"),
        ("g.", "ATGGCTTAA", "ATGACATAA", {}, "g.[4G>A;6T>A]"),
        ("g.", "ATGGCTTAA", "ATGACATAA", {"merge_one_nt": "always"}, "g.4_6delinsACA"),
        # duplication at the 3' end; insertions at either end have only one flank
        ("g.", "GATTACA", "GATTACACA", {}, "g.6_7dup"),
        ("g.", "GATTACA", "CGATTACA", {}, "g.1delinsCG"),
        ("g.", "GATTACA", "GATTACAG", {}, "g.7delinsAG"),
        # inversion
        ("g.", "GATTACA", "GTAATCA", {}, "g.2_5inv"),
        # inserted copies (inverted copies too) are referenced from 10 nucleotides on
        (
            "g.",
            "AAAAAAAAAACGTACGTACGTTTTTTTTTT",
            "AAAAAAAAAACGTACGTACGTTTTTCGTACGTACGTTTTT",
            {},
            "g.25_26ins11_20",
        ),
        (
            "g.",
            "AAAAAAAAAACGTACGTACGTTTTTTTTTT",
            "AAAAAAAAAACGTACGTACGTTTTTCGTACGTACGTTTTT",
            {"min_copy_length": 20},
            "g.25_26insCGTACGTACG",
        ),
        ("g.", "AAAAACGATTGCAACTTTTTCCCCC", "AAAAACGATTGCAACTTTTTGTTGCAATCGCCCCC", {}, "g.20_21ins6_15inv"),
    ],
)
def test_nucleotide(prefix, ref, alt, options, expected):
    """nucleotide descriptions"""
    assert extract_variant_string(prefix, ref, alt, **options) == expected


@pytest.mark.parametrize(
    "ref,alt,options,expected",
    [
        ("ATGGTTGGTTCAGGTTAA", "ATGGCTGGTTCAGCTTAA", {}, "p.[Val2Ala;Gly5Ala]"),
        # offset counts nucleotides; translation starts at the next codon boundary
        ("ATGGTTGGTTCAGGTTAA", "ATGGCTGGTTCAGCTTAA", {"offset": 3}, "p.[Val3Ala;Gly6Ala]"),
        ("CATGGTTGGTTCATAA", "CATGGTTGCTTCATAA", {"offset": 1}, "p.Val4Leu"),
        # synonymous
        ("ATGGTTGGTTCATAA", "ATGGTTGGCTCATAA", {}, "p.Gly3="),
        ("ATGGTTGGTTCATAA", "ATGGTTGGTTCATAG", {}, "p.Ter5="),
        # in-frame deletion, duplication, deletion-insertion
        ("ATGGTTGGTTCATAA", "ATGGTTTCATAA", {}, "p.Gly3del"),
        ("ATGGTTGGTTCATAA", "ATGGTTGGTGGTTCATAA", {}, "p.Gly3dup"),
        # new stop codons
        ("ATGGTTGGTTCATAA", "ATGGTTTGATCATAA", {}, "p.Gly3Ter"),
        ("ATGGTTGGTTCATAA", "ATGGTTGGTTAGTAA", {}, "p.Ser4Ter"),
        ("ATGGTTGGTTCATAA", "ATGGTTCTGTAGTCATAA", {}, "p.Gly3delinsLeuTer"),
        # an insertion containing a stop is an insertion (HGVS protein insertion examples)
        ("ATGAAAATGCATTGGTAA", "ATGAAAATGGGGTAGCATTGGTAA", {}, "p.Met3_His4insGlyTer"),
        # (c.6_7insTCATCATGAGCTCCC, as in the spec's NP_004371.2:p.(Pro46_Asn47insSerSerTer))
        ("ATGCCTAACGGCTTTTAA", "ATGCCTTCATCATGAGCTCCCAACGGCTTTTAA", {}, "p.Pro2_Asn3insSerSerTer"),
        # stop codon changed: extension (with other changes: in an allele)
        ("ATGGTTGGTTCATAA", "ATGGTTGGTTCACAAGGTTGAAAA", {}, "p.Ter5GlnextTer2"),
        (
            "ATGGCTCCAAATCACGTGTACACTCAAACCATTTAA",
            "ATGGCTCCAAATCACATGTACACTCAAACCATTCAA",
            {},
            "p.[Val6Met;Ter12GlnextTer?]",
        ),
        # stop codon unchanged: residues added before it are an insertion or duplication
        ("ATGGTTGGTTCATAA", "ATGGTTGGTTCAGGTTAA", {}, "p.Ser4_Ter5insGly"),
        ("ATGGTTGGTTCATAA", "ATGGTTGGTTCATCATAA", {}, "p.Ser4dup"),
        # a new stop before the lost reference stop
        ("ATGCAGGTGTTGCGCTGCTTGTAA", "ATGCATGTGTTGCGCTGCTAGCAA", {}, "p.[Gln2His;Leu7Ter]"),
        # start codon lost
        ("ATGGTTGGTTCATAA", "ATAGTTGGTTCATAA", {}, "p.Met1?"),
        # frameshift, long and short form; no stop codon in the given sequence: Ter?
        ("ATGGTTGGTTCAAAACCC", "ATGGTTGTTCAAAACCC", {}, "p.Gly3ValfsTer?"),
        ("ATGGTTGGTTCAAAACCC", "ATGGTTGTTCAAAACCC", {"fs_short": True}, "p.Gly3fs"),
        ("ATGGTTGGTTCATAAGG", "ATGGTTGGTTTCATAAGG", {}, "p.Ser4PhefsTer?"),
        # effect beyond the end of the given sequence
        ("ATGGTTGGTTCATAA", "ATGGTTGGTTCATA", {}, "p.?"),
    ],
)
def test_protein(ref, alt, options, expected):
    """protein descriptions"""
    assert extract_variant_string("p.", ref, alt, **options) == expected


def test_extract_variants_returns_descriptions_without_prefix():
    assert extract_variants("g.", "GATTACA", "GTTTAGA") == ["2A>T", "6C>G"]
    assert not extract_variants("g.", "GATTACA", "GATTACA")


def test_max_mutations():
    assert extract_variant_string("g.", "GATTACA", "GTTTAGA", max_mutations=2) == "g.[2A>T;6C>G]"
    with pytest.raises(TooManyVariationsException):
        extract_variant_string("g.", "GATTACA", "GTTTAGA", max_mutations=1)
    assert issubclass(TooManyVariationsException, ValueError)


@pytest.mark.parametrize(
    "args,options",
    [
        (("g.", "GATXACA", "GATTACA"), {}),
        (("g.", "GATTACA", "GA-TACA"), {}),
        (("g.", "", "GATTACA"), {}),
        (("x.", "GATTACA", "GATGACA"), {}),
        (("g", "GATTACA", "GATGACA"), {}),
        (("g.", "GATTACA", "GATGACA"), {"merge_one_nt": "sometimes"}),
    ],
)
def test_invalid_input(args, options):
    with pytest.raises(ValueError):
        extract_variant_string(*args, **options)


def test_helpers():
    assert reverse_complement("AACGTN") == "NACGTT"
    assert translate("ATGGATTAAGGG") == "MD*"
    assert translate("ATGGATTAAGGG", to_stop=False) == "MD*G"


def test_version_matches_metadata():
    importlib_metadata = pytest.importorskip("importlib.metadata")
    try:
        version = importlib_metadata.version("hgvs_extractor")
    except importlib_metadata.PackageNotFoundError:
        pytest.skip("package not installed")
    assert hgvs_extractor.__version__ == version


@pytest.mark.parametrize(
    "prefix,ref,alt,options,expected",
    [
        # an insertion at each end of the reference, the first merged with the change after it
        ("g.", "AAA", "CACAAC", {}, "g.[1delinsCAC;3delinsAC]"),
        ("g.", "CA", "ACCAC", {}, "g.1_2delinsACCAC"),
        # a copy reference needs a range of at least two
        ("g.", "CT", "A", {"min_copy_length": 1}, "g.1_2delinsA"),
        # the variant protein continues after the end of the reference translation
        ("p.", "AAA", "AAAAAA", {}, "p.Lys1dup"),
        ("p.", "AAAN", "AAANTAANTT", {"offset": 68}, "p.?"),
        # no complete codon in the reference
        ("p.", "AAA", "AAAAAA", {"offset": 1}, "p.?"),
        # stops inserted after the stop codon do not change the protein
        ("p.", "AAAACAATAA", "AAAAAAACAATAAAAATAA", {"offset": 134}, "p.Lys46dup"),
        (
            "p.",
            "ATGTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTATAA",
            "ATGATTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTATAATAATAA",
            {},
            "p.Phe2Ile",
        ),
    ],
)
def test_regressions_found_by_fuzzing(prefix, ref, alt, options, expected):
    """cases found by the Hypothesis fuzz tests (tests/test_fuzz.py)"""
    assert extract_variant_string(prefix, ref, alt, **options) == expected


@pytest.mark.parametrize("prefix", ["g.", "n.", "m.", "o.", "p."])
def test_negative_offset_needs_c_or_r_coordinates(prefix):
    """found by fuzzing: g.0dup; only c. and r. coordinates go below 1"""
    with pytest.raises(ValueError):
        extract_variant_string(prefix, "ATGAAA", "ATGAAAA", offset=-1)


@pytest.mark.parametrize("region,spacing", [(80, 6), (260, 6)])
def test_large_clusters_of_changes(region, spacing):
    """a densely changed region: searched with fewer inversion candidates (above 50 x 50),
    or not refined at all (above 200), and still described correctly"""
    rng = random.Random(region)
    ref = "".join(rng.choices("ACGT", k=region + 40))
    alt = list(ref)
    for i in range(20, 20 + region, spacing):  # a change every few bases: one cluster
        alt[i] = "ACGT"[("ACGT".index(alt[i]) + 1) % 4]
    alt = "".join(alt)
    description = extract_variant_string("g.", ref, alt)
    assert apply_nucleotide(description, ref) == alt


def test_long_sequence_with_scattered_changes():
    """found by benchmarking: a long changed region is aligned in a band, so changes far
    apart are described separately (not as one delins of everything between them)"""
    rng = random.Random(10)
    ref = "".join(rng.choices("ACGT", k=6000))
    alt = ref[:1000] + "T" + ref[1001:3000] + ref[3002:5000] + "GGA" + ref[5000:]
    if ref[1000] == "T":
        alt = alt[:1000] + "G" + alt[1001:]
    description = extract_variant_string("g.", ref, alt)
    assert apply_nucleotide(description, ref) == alt
    assert description.count(";") == 2, description


@pytest.mark.parametrize("aligner", ["_align_edits", "_align"])
def test_too_different_to_align(aligner, monkeypatch):
    """when the alignment band would be too large, the region is one change"""
    # pylint: disable=protected-access
    monkeypatch.setattr(hgvs_extractor.extractor, "_opcodes", None)  # the banded path, not rapidfuzz
    monkeypatch.setattr(hgvs_extractor.extractor, "_edit_distance", lambda ref, alt, score_cutoff=None: 10_000)
    rng = random.Random(11)
    ref, alt = "".join(rng.choices("ACGT", k=1000)), "".join(rng.choices("ACGT", k=1000))
    with pytest.raises(hgvs_extractor.extractor._RegionTooDifferent):
        getattr(hgvs_extractor.extractor, aligner)(ref, alt)
    assert extract_variant_string("g.", ref, alt).startswith("g.1_1000delins")


def test_many_changes(monkeypatch):
    """an edit distance above the first cutoff for the band width (64) is found in a second
    step; one below it in the first"""
    calls, answer = [], {"distance": 100}

    def distance(_ref, _alt, score_cutoff=None):  # as rapidfuzz's, for any environment
        calls.append(score_cutoff)
        return min(answer["distance"], score_cutoff + 1) if score_cutoff is not None else answer["distance"]

    monkeypatch.setattr(hgvs_extractor.extractor, "_opcodes", None)  # the banded path, not rapidfuzz
    monkeypatch.setattr(hgvs_extractor.extractor, "_edit_distance", distance)
    rng = random.Random(12)
    ref = "".join(rng.choices("ACGT", k=500))
    alt = list(ref)
    for i in range(0, 500, 5):  # about 100 substitutions
        alt[i] = "ACGT"[("ACGT".index(alt[i]) + 1) % 4]
    alt = "".join(alt)
    assert apply_nucleotide(extract_variant_string("g.", ref, alt), ref) == alt
    assert calls[0] == 64 and calls[1] > 64
    calls.clear()
    answer["distance"] = 1
    assert extract_variant_string("g.", "GATTACA", "GATGACA") == "g.4T>G"
    assert calls == [64]


def test_short_regions_use_rapidfuzz_when_installed(monkeypatch):
    """a short changed region is aligned by rapidfuzz when it is installed, a long one by the
    banded alignment; without rapidfuzz, always the banded alignment"""
    # pylint: disable=protected-access
    calls = []
    real = hgvs_extractor.extractor._opcodes
    if real is None:
        pytest.skip("rapidfuzz not installed")

    def spy(ref, alt):
        calls.append(len(ref))
        return real(ref, alt)

    monkeypatch.setattr(hgvs_extractor.extractor, "_opcodes", spy)
    rng = random.Random(13)
    short = "".join(rng.choices("ACGT", k=300))
    assert extract_variant_string("g.", short, short[:100] + "T" + short[101:]).startswith("g.101")
    assert calls == [1]
    # the changed region itself is longer than the limit (the limit is on the region, not the read)
    middle = hgvs_extractor.extractor.RAPIDFUZZ_MAX_REGION + 500
    long_ref = short[:100] + "".join(rng.choices("ACGT", k=middle)) + short[100:]
    long_alt = short[:100] + "".join(rng.choices("ACGT", k=middle)) + short[100:]
    extract_variant_string("g.", long_ref, long_alt)
    assert calls == [1]  # not called for the long region
    monkeypatch.setattr(hgvs_extractor.extractor, "_opcodes", None)
    extract_variant_string("g.", short, short[:100] + "T" + short[101:])
    assert calls == [1]


def test_rapidfuzz_path_too_different_is_one_change(monkeypatch):
    """the rapidfuzz path describes a region too different for the band as one change, as the
    banded path does"""
    monkeypatch.setattr(hgvs_extractor.extractor, "_edit_distance", lambda ref, alt, score_cutoff=None: 10_000)
    rng = random.Random(14)
    ref, alt = "".join(rng.choices("ACGT", k=2500)), "".join(rng.choices("ACGT", k=2500))
    assert extract_variant_string("g.", ref, alt).startswith("g.1_2500delins")


def _whole_protein(ref, alt):
    """the protein description from the whole translation (the window switched off)"""
    # pylint: disable=protected-access
    with mock.patch.object(hgvs_extractor.extractor, "_protein_window", lambda *args: None):
        return extract_variant_string("p.", ref, alt)


def test_protein_window_stop_in_identical_prefix():
    """a stop codon in the identical prefix ends both translations alike: no change"""
    rng = random.Random(20)
    codons = ["GCT", "GCC", "AAA", "GAT", "CTG"]
    prefix = (
        "ATG"
        + "".join(rng.choice(codons) for _ in range(120))
        + "TAA"
        + "".join(rng.choice(codons) for _ in range(120))
    )
    alt = prefix[:-9] + "GGT" + prefix[-6:]  # a change far after the stop
    assert alt != prefix
    assert extract_variant_string("p.", prefix, alt) == "p.="
    assert _whole_protein(prefix, alt) == "p.="


def test_protein_window_falls_back_when_a_shift_reaches_the_window_edge():
    """a deletion among 30 alanine codons, with different synonymous codons, moves 3' through the
    run to its end, which is in the last residues of the window: the window falls back to the
    whole translation, which gives the description"""
    rng = random.Random(21)
    head = "ATG" + "".join(rng.choices(["AAA", "GAT", "CTG", "TTA"], k=150))
    run = "".join(rng.choices(["GCT", "GCC", "GCA", "GCG"], k=30))
    tail = "".join(rng.choices(["AAA", "GAT", "CTG", "TTA"], k=150)) + "TAA"
    ref = head + run + tail
    alt = head + run[3:] + tail  # one alanine fewer, at the start of the run
    assert _protein_window_or_none(ref, alt) is None
    assert extract_variant_string("p.", ref, alt) == _whole_protein(ref, alt)


@pytest.mark.skipif(COMPILED, reason="the compiled module calls _protein_window directly")
def test_protein_window_long_coding_sequence(monkeypatch):
    """a long coding sequence with an in-frame change: the window gives the whole translation's answer"""
    rng = random.Random(22)
    codons = ["GCT", "GCC", "AAA", "GAT", "CTG", "TTA", "GGT", "CCA", "ACT", "TCT"]
    ref = "ATG" + "".join(rng.choices(codons, k=1500)) + "TAA"
    alt = ref[:3000] + "GGT" + ref[3003:]  # a codon replaced in the middle
    calls = []
    original = hgvs_extractor.extractor._protein_window  # pylint: disable=protected-access

    def spy(*args):
        result = original(*args)
        calls.append(result is not None)
        return result

    monkeypatch.setattr(hgvs_extractor.extractor, "_protein_window", spy)
    assert extract_variant_string("p.", ref, alt) == _whole_protein(ref, alt)
    assert calls == [True]


def _protein_window_or_none(ref, alt):
    """the window's descriptions, or None when it falls back"""
    # pylint: disable=protected-access
    return hgvs_extractor.extractor._protein_window(ref, alt, 0, False, 3)


@pytest.mark.parametrize(
    "forward,start,expected",
    [
        ("===", 5, []),  # no edits at all
        ("XX=", 0, [[0, 2, 0, 2]]),  # a substitution run
        ("IDX=D", 0, [[0, 2, 0, 2], [3, 4, 3, 3]]),  # I D X is one region, then a deletion after a match
        ("I=D", 0, [[0, 0, 0, 1], [1, 2, 2, 2]]),  # two regions: an insertion, then a deletion
        ("==XXD==I", 10, [[12, 15, 12, 14], [17, 17, 16, 17]]),  # an offset start, an insertion at the end
    ],
)
def test_blocks_from_opcodes(forward, start, expected):
    """runs of changed opcodes are the changed regions, with positions from the start"""
    # pylint: disable=protected-access
    module = hgvs_extractor.extractor
    opcodes = opcodes_from_ops(list(reversed(forward)))
    assert module._blocks_from_opcodes(opcodes, start) == expected


def test_opcodes_from_ops():
    """equal runs and change runs, as rapidfuzz gives them; the operations are in reverse order"""
    # pylint: disable=protected-access
    module = hgvs_extractor.extractor
    assert opcodes_from_ops(["D", "I", "X", "=", "=", "I"]) == [
        module.Opcode("insert", 0, 0, 0, 1),
        module.Opcode("equal", 0, 2, 1, 3),
        module.Opcode("replace", 2, 4, 3, 5),  # X, I and D together: a run of changes
    ]


def test_fastprefix_and_python_common_length_agree(monkeypatch):
    """the common prefix and suffix are the same with fastprefix and in Python"""
    # pylint: disable=protected-access
    module = hgvs_extractor.extractor
    if module._shared_prefix is None:  # without fastprefix, simple stand-ins test the same logic
        monkeypatch.setattr(module, "_shared_prefix", lambda x, y: len(os.path.commonprefix([x, y])))
        monkeypatch.setattr(module, "_shared_suffix", lambda x, y: len(os.path.commonprefix([x[::-1], y[::-1]])))
    rng = random.Random(4)
    for _ in range(3000):
        x = "".join(rng.choices("AC", k=rng.randint(0, 30)))
        y = "".join(rng.choices("AC", k=rng.randint(0, 30)))
        limit = min(len(x), len(y))
        for from_end in (False, True):
            assert module._common_length(x, y, limit, from_end) == module._common_length_python(x, y, limit, from_end)


def test_common_length_falls_back_to_python(monkeypatch):
    """without fastprefix, the Python common prefix and suffix are used"""
    # pylint: disable=protected-access
    monkeypatch.setattr(hgvs_extractor.extractor, "_shared_prefix", None)
    monkeypatch.setattr(hgvs_extractor.extractor, "_shared_suffix", None)
    assert hgvs_extractor.extractor._common_length("ACGTT", "ACGAT", 5, False) == 3
    assert hgvs_extractor.extractor._common_length("ACGTT", "ACGAT", 5, True) == 1


@pytest.mark.parametrize("aligner", ["_align_edits", "_align"])
def test_align_empty(aligner):
    """nothing to align gives no opcodes"""
    # pylint: disable=protected-access
    assert getattr(hgvs_extractor.extractor, aligner)("", "") == []


def test_blocks_from_opcodes_consecutive_changes():
    """changed opcodes that follow one another (as rapidfuzz gives them) are one region"""
    # pylint: disable=protected-access
    module = hgvs_extractor.extractor
    opcode = module.Opcode
    opcodes = [opcode("replace", 0, 2, 0, 2), opcode("delete", 2, 3, 2, 2), opcode("insert", 3, 3, 2, 4)]
    assert module._blocks_from_opcodes(opcodes, 0) == [[0, 3, 0, 4]]


def test_build_is_the_expected_one():
    """the tests ran against the build that the environment says they should (compiled or pure)"""
    expected = os.environ.get("HGVS_EXTRACTOR_EXPECT_COMPILED")
    if expected is None:
        pytest.skip("HGVS_EXTRACTOR_EXPECT_COMPILED not set")
    assert COMPILED == (expected == "1")
