"""Tests of apply_variant_string, which reverses extract_variant_string.

* round trips: the variant sequence extracted for random changes (every kind of coordinate, offset,
  option and strand) is reproduced from the reference by applying its description;
* the result agrees with the independent apply_nucleotide of the test helpers;
* anything that is not a description the extractor writes, or does not fit the reference, is an error.
"""

import os
import random

import pytest
from hgvs_apply import apply_nucleotide
from test_properties import mutate

from hgvs_extractor import ReferenceMismatchError, apply_variant_string, extract_variant_string

CASES = int(os.environ.get("HGVS_EXTRACTOR_PROPERTY_CASES", "3000"))


@pytest.mark.parametrize("seed", [1, 2, 3])
def test_round_trip(seed):
    """extract, then apply, gives back the variant sequence, whatever the options"""
    rng = random.Random(seed)
    for n in range(CASES):
        ref = "".join(rng.choices(rng.choice(["ACGT", "AT", "A"]), k=rng.randint(2, 60 if n % 7 else 300)))
        alt = mutate(rng, ref) if n % 10 else "".join(rng.choices("ACGT", k=rng.randint(1, 60)))
        if alt == ref:
            continue
        kind = rng.choice("gcnmor")
        offset = rng.choice([0, 1000] if kind in "gnmo" else [0, 99, -1, -30, -200])
        options = {"merge_one_nt": rng.choice(["codon", "always", "never"])}
        if n % 3 == 0:
            options["min_copy_length"] = rng.choice([2, 3, 5])
        minus_strand = n % 5 == 0
        description = extract_variant_string(kind + ".", ref, alt, offset=offset, minus_strand=minus_strand, **options)
        context = (ref, alt, offset, minus_strand, description)
        assert apply_variant_string(description, ref, offset, minus_strand) == alt, context
        if not minus_strand:
            assert apply_nucleotide(description, ref, offset) == alt, context


@pytest.mark.parametrize(
    "description,ref,offset,expected",
    [
        ("g.=", "GATTACA", 0, "GATTACA"),
        ("g.4T>C", "GATTACA", 0, "GATCACA"),
        ("g.5del", "TGGGGCAT", 0, "TGGGCAT"),
        ("g.3_4del", "GATTACA", 0, "GAACA"),
        ("g.4dup", "GATTACA", 0, "GATTTACA"),
        ("g.3_4dup", "GATTACA", 0, "GATTTTACA"),
        ("g.4_5insGG", "GATTACA", 0, "GATTGGACA"),
        ("g.4_5ins1_3", "GATTACA", 0, "GATTGATACA"),
        ("g.4_5ins1_3inv", "GATTACA", 0, "GATTATCACA"),
        ("g.3_6inv", "GATTACA", 0, "GAGTAAA"),
        ("g.2_3delinsCCC", "GATTACA", 0, "GCCCTACA"),
        ("g.2delinsCC", "GATTACA", 0, "GCCTTACA"),
        ("g.2_3delins5_7", "GATTACA", 0, "GACATACA"),
        ("g.[3dup;7A>T]", "GATTACA", 0, "GATTTACT"),
        ("g.[1_2insA;2_3inv]", "GATTACA", 0, "GAATTACA"),  # an inversion directly after an insertion
        ("g.[3_4inv;5A>T]", "GATTACA", 0, "GAAATCA"),
        # coordinates start after the offset
        ("g.1005T>C", "GATTACA", 1001, "GATCACA"),
        # c. and r. skip position 0
        ("c.-1A>G", "CATGACA", -3, "CGTGACA"),
        ("c.-1_1insT", "CATGACA", -3, "CATTGACA"),
        ("c.1_2del", "CATGACA", -3, "CAACA"),
        ("c.1T>G", "CATGACA", -3, "CAGGACA"),
        ("c.1C>T", "CATGACA", 0, "TATGACA"),
        ("r.-1g>u", "GATTACA", -2, "TATTACA"),
        # a reference label is ignored
        ("NM_004006.2:c.2A>G", "CATGACA", 0, "CGTGACA"),
        ("NC_000023.11:g.=", "CATGACA", 0, "CATGACA"),
        # RNA is written in lowercase with u, and the result is DNA like the extractor's
        ("r.2a>u", "CATGACA", 0, "CTTGACA"),
        ("r.2_3insguu", "CATGACA", 0, "CAGTTTGACA"),
        ("r.2_5delinsuu", "CAUGACA", 0, "CTTCA"),
        ("g.2A>T", "cAtgaca", 0, "CTTGACA"),
        ("g.2A>T", "CAUGACA", 0, "CTTGACA"),
        # a reference N may be named, and is carried over where the change keeps it
        ("g.2N>T", "CNTGACA", 0, "CTTGACA"),
        ("g.4T>A", "CNTTACA", 0, "CNTAACA"),
    ],
)
def test_apply(description, ref, offset, expected):
    assert apply_variant_string(description, ref, offset) == expected


def test_apply_minus_strand():
    """the description is of the reverse complement of the reference, and so is the result"""
    assert apply_variant_string("g.2T>C", "TGTCAC", minus_strand=True) == "TGTCGC"  # GTGACA -> GCGACA
    assert apply_variant_string("g.1G>A", "TGTCAC", minus_strand=True) == "TGTCAT"
    ref, alt = "GATTACAGG", "GATTTACAGG"
    description = extract_variant_string("g.", ref, alt, minus_strand=True)
    assert apply_variant_string(description, ref, minus_strand=True) == alt


UNSUPPORTED = [
    "",
    "=",
    "g.",
    "5del",  # no coordinate type
    "g.5delA",  # the extractor does not write the deleted sequence
    "g.5insA",
    "g.5_6insN",  # uncertain: any base
    "g.5A>N",
    "g.5_6insnn",
    "g.5_6insACGU",
    "g.5_6insAC GT",
    "g.5_6ins",
    "g.5del;7del",  # an allele needs brackets
    "g.[5del]",  # and two changes or more
    "g.[5del;7del",
    "g.5del;7del]",
    "g.[5del;]",
    "g.[;5del]",
    "g.[5del;;7del]",
    "g.(5_6)del",  # uncertain
    "g.5_?del",
    "g.?",
    "g.5del?",
    "g.5=",  # the extractor writes g.= and no change within a description
    "g.5_6=",
    "g.5_6[2]",
    "g.0del",
    "g.05del",
    "g.+5del",
    "g.5+3del",  # intronic
    "g.5-3del",
    "c.*5del",  # 3' UTR
    "g.5_5del",  # not written as a range
    "g.6_5del",
    "g.5_6inv_7",
    "g.5inv",  # an inversion has at least two bases
    "g.5_6_7del",
    "g.5_7ins1_3",  # not adjacent
    "g.5ins1_3",
    "g.5_6ins3_1",
    "g.5_6ins3_3",
    "g.5_6ins3",  # a copy is a range
    "g.5_6ins1_3_4",
    "g.5_6insinv",
    "g.5A>T>C",
    "g.5_6A>T",
    "g.5A>A",  # no change
    "g.5T>a",  # wrong case
    "g.5a>T",
    "g.5U>A",
    "g.5A>U",
    "g.5_6insau",  # DNA is uppercase and has T
    "g.5_6insAU",
    "r.5A>U",  # RNA is lowercase and has u
    "r.5a>t",
    "r.5_6insACG",
    "r.5_6instt",
    "g.[5del;5del]",  # overlapping
    "g.[5_7del;6del]",
    "g.[6del;5del]",  # out of order
    "g.[5_6insA;5_6insC]",  # two insertions at one point
    "g.[5_8inv;7_8dup]",
    "g.[1_2insA;2_3ins1_2;1G>T]",
    "g.5del 7del",
    " g.5del",
    "g.5del ",
    "g.5\ndel",
    "g.5deldel",
    "g.5dup2",
    "g.5delins",
    "g.5delinsN",
    "x.5del",  # unknown coordinate types
    "G.5del",
    "gg.5del",
    "5del:g.",
    "NM_1:5del",
    "p.Trp5del",  # protein
    "p.=",
    "p.?",
    "p.Met1?",
    "NP_003997.1:p.Trp4Ter",
]


@pytest.mark.parametrize("description", UNSUPPORTED)
def test_unsupported_description(description):
    with pytest.raises(ValueError) as caught:
        apply_variant_string(description, "GATTACAGATTACA")
    assert not isinstance(caught.value, ReferenceMismatchError), description


@pytest.mark.parametrize(
    "description,ref,offset",
    [
        ("g.2T>C", "GATTACA", 0),  # the reference base is A
        ("g.3A>C", "GATTACA", 0),
        ("g.2N>C", "GATTACA", 0),
        ("g.8A>C", "GATTACA", 0),  # outside the reference
        ("g.1A>C", "GATTACA", 1),  # the reference starts at position 2
        ("g.9A>C", "GATTACA", 1),
        ("g.8del", "GATTACA", 0),
        ("g.7_8del", "GATTACA", 0),
        ("g.7_8dup", "GATTACA", 0),
        ("g.7_8inv", "GATTACA", 0),
        ("g.7_8insA", "GATTACA", 0),
        ("g.-1_1insA", "GATTACA", 0),
        ("g.1_8delinsA", "GATTACA", 0),
        ("g.2_3ins1_8", "GATTACA", 0),
        ("g.2_3ins6_8", "GATTACA", 0),
        ("g.[2A>C;9del]", "GATTACA", 0),
        ("c.-4del", "GATTACA", -3),  # before the reference
        ("c.6del", "GATTACA", -3),  # after the reference: the last base is c.5
        ("c.-1G>A", "GATTACA", -3),  # c.-1 is base 3: T
        ("c.1G>A", "GATTACA", -3),  # c.1 is base 4: T
        ("g.-1del", "GATTACA", 0),
        ("g.1del", "GATTACA", 1),
        ("r.2g>a", "GATTACA", 0),  # the base is a
        ("r.1c>a", "GATTACA", 0),
    ],
)
def test_reference_mismatch(description, ref, offset):
    with pytest.raises(ReferenceMismatchError):
        apply_variant_string(description, ref, offset)
    with pytest.raises(ValueError):
        apply_variant_string(description, ref, offset)


@pytest.mark.parametrize("ref", ["", " ", "GATTAXA", "GATT ACA", "GATTACA1", "G-A"])
def test_invalid_reference(ref):
    with pytest.raises(ValueError, match="Invalid reference sequence"):
        apply_variant_string("g.=", ref)


def test_negative_offset_only_for_coding_and_rna():
    assert apply_variant_string("c.-1G>T", "GATTACA", -2) == "TATTACA"
    assert apply_variant_string("c.1A>T", "GATTACA", -2) == "GTTTACA"
    assert apply_variant_string("r.-1g>u", "GATTACA", -2) == "TATTACA"
    for kind in "gnmo":
        with pytest.raises(ValueError, match="Negative offset"):
            apply_variant_string(f"{kind}.1del", "GATTACA", -1)


def test_description_must_be_a_string():
    with pytest.raises(TypeError):
        apply_variant_string(None, "GATTACA")  # type: ignore[arg-type]


def test_uncertain_variants_are_not_applied():
    """a variant sequence with a base that is not known cannot be reproduced"""
    description = extract_variant_string("g.", "GATTACA", "GATNACA")
    assert description == "g.4T>N"
    with pytest.raises(ValueError, match="Unsupported variant base"):
        apply_variant_string(description, "GATTACA")
    description = extract_variant_string("g.", "GATTACA", "GATTNNACA")
    with pytest.raises(ValueError, match="Unsupported inserted sequence"):
        apply_variant_string(description, "GATTACA")
