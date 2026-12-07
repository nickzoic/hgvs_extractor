"""Randomized property tests (seeded, so they are reproducible).

For random reference sequences and random changes, check that:

* applying the extracted description to the reference gives the variant sequence;
* deletions and duplications are at their most 3' position (3' rule);
* protein descriptions reproduce the variant protein, frameshifts give the right first
  changed residue and stop position, and a new stop codon is always described as Ter;
* the banded alignment gives exactly the same result as a full alignment.

Set HGVS_EXTRACTOR_PROPERTY_CASES to change the number of random cases per test.
"""

import difflib
import os
import random
import re

import pytest
from hgvs_apply import apply_nucleotide, check_protein, opcodes_from_ops, revcomp

import hgvs_extractor.extractor as extractor_module
from hgvs_extractor import extract_variant_string

CASES = int(os.environ.get("HGVS_EXTRACTOR_PROPERTY_CASES", "3000"))
SENSE_CODONS = [codon for codon, aa in extractor_module.CODON_TABLE.items() if aa != "*"]


def mutate(rng: random.Random, seq: str) -> str:
    """apply 1-3 random substitutions, deletions, insertions, duplications, inversions or delins"""
    s = list(seq)
    for _ in range(rng.randint(1, 3)):
        i = rng.randrange(len(s))
        op = rng.choice("sdiDvx")
        if op == "s":
            s[i] = rng.choice("ACGT")
        elif op == "d":
            del s[i : i + rng.randint(1, 4)]
        elif op == "i":
            s[i:i] = rng.choices("ACGT", k=rng.randint(1, 5))
        elif op == "D":
            length = rng.randint(1, 4)
            s[i:i] = s[max(0, i - length) : i]
        elif op == "v":
            length = rng.randint(2, 6)
            s[i : i + length] = list(revcomp("".join(s[i : i + length])))
        else:
            s[i : i + rng.randint(1, 3)] = rng.choices("ACGT", k=rng.randint(1, 4))
        if not s:
            s = list(rng.choice("ACGT"))
    return "".join(s)


def nucleotide_cases(seed: int):
    rng = random.Random(seed)
    for n in range(CASES):
        alphabet = "ACGT" if n % 2 else "AT"  # every other case highly repetitive
        ref = "".join(rng.choices(alphabet, k=rng.randint(8, 40)))
        alt = mutate(rng, ref)
        if alt == ref:
            continue
        kind = rng.choice("gcr")
        offset = 0 if kind == "g" else rng.choice([0, 99, -30])
        merge = rng.choice(["codon", "always", "never"])
        yield kind, ref, alt, offset, merge


@pytest.mark.parametrize("seed", [1, 2])
def test_nucleotide_round_trip(seed):
    """applying the extracted description to the reference gives the variant"""
    for kind, ref, alt, offset, merge in nucleotide_cases(seed):
        extracted = extract_variant_string(kind + ".", ref, alt, offset=offset, merge_one_nt=merge)
        assert apply_nucleotide(extracted, ref, offset) == alt, (ref, alt, offset, extracted)


@pytest.mark.parametrize("seed", [3])
def test_nucleotide_3prime_rule(seed):
    """a single deletion or duplication cannot be moved further 3'"""
    for _, ref, alt, _, _ in nucleotide_cases(seed):
        extracted = extract_variant_string("g.", ref, alt)
        if m := re.fullmatch(r"g\.(\d+)(?:_(\d+))?(del|dup)", extracted):
            start, end = int(m.group(1)) - 1, int(m.group(2) or m.group(1)) - 1
            assert end + 1 >= len(ref) or ref[start] != ref[end + 1], (ref, alt, extracted)


def protein_cases(seed: int):
    rng = random.Random(seed)
    for _ in range(CASES):
        ref = "ATG" + "".join(rng.choice(SENSE_CODONS) for _ in range(rng.randint(4, 15))) + "TAA"
        s = list(ref)
        i = rng.randrange(3, len(ref) - 3)
        kind = rng.choice(["inframe", "frameshift", "substitution"])
        if kind == "inframe":
            length = rng.choice([3, 6])
            if rng.random() < 0.5:
                del s[i : i + length]
            elif rng.random() < 0.5:
                s[i:i] = rng.choices("ACGT", k=length)
            else:
                s[i:i] = s[max(3, i - length) : i]
        elif kind == "frameshift":
            if rng.random() < 0.5:
                del s[i : i + rng.choice([1, 2, 4])]
            else:
                s[i:i] = rng.choices("ACGT", k=rng.choice([1, 2, 4]))
        else:
            for _ in range(rng.randint(1, 3)):
                s[rng.randrange(3, len(s))] = rng.choice("ACGT")
        yield ref, "".join(s)


@pytest.mark.parametrize("seed", [4, 5])
def test_protein_consequence(seed):
    """protein descriptions are consistent with the translated sequences"""
    for ref, alt in protein_cases(seed):
        check_protein(ref, alt, extract_variant_string("p.", ref, alt))


def test_protein_check_catches_unlabelled_new_stop():
    """the check above rejects a description that hides a new stop codon"""
    with pytest.raises(AssertionError):
        check_protein("ATGGTTGGTTCATAA", "ATGGTTTGATCATAA", "p.Gly3_Ser4del")


def full_alignment_edits(ref: str, alt: str) -> list[extractor_module.Opcode]:
    """unbanded version of extractor._align_edits (fewest edits), for comparison"""
    n, m = len(ref), len(alt)
    dist = [list(range(m + 1))] + [[i] + [0] * m for i in range(1, n + 1)]
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            dist[i][j] = min(dist[i - 1][j - 1] + (ref[i - 1] != alt[j - 1]), dist[i - 1][j] + 1, dist[i][j - 1] + 1)
    ops, i, j = [], n, m
    while i or j:
        if i and j and dist[i][j] == dist[i - 1][j - 1] + (ref[i - 1] != alt[j - 1]):
            ops.append("=" if ref[i - 1] == alt[j - 1] else "X")
            i, j = i - 1, j - 1
        elif i and dist[i][j] == dist[i - 1][j] + 1:
            ops.append("D")
            i -= 1
        else:
            ops.append("I")
            j -= 1
    return opcodes_from_ops(ops)


def full_alignment(ref: str, alt: str) -> list[extractor_module.Opcode]:
    """unbanded version of extractor._align (fewest edits + changes, then edits), for comparison"""
    n, m = len(ref), len(alt)
    k = n + m + 2
    extend, start, inf = k + 1, 2 * k + 1, 3 * (n + m + 1) * k
    same = [[inf] * (m + 1) for _ in range(n + 1)]
    edit = [[inf] * (m + 1) for _ in range(n + 1)]
    same[0][0] = 0
    for j in range(1, m + 1):
        edit[0][j] = start + (j - 1) * extend
    for i in range(1, n + 1):
        edit[i][0] = start + (i - 1) * extend
        for j in range(1, m + 1):
            if ref[i - 1] == alt[j - 1]:
                same[i][j] = min(same[i - 1][j - 1], edit[i - 1][j - 1])
                best = inf
            else:
                best = min(same[i - 1][j - 1] + start, edit[i - 1][j - 1] + extend)
            best = min(best, same[i - 1][j] + start, edit[i - 1][j] + extend)
            edit[i][j] = min(best, same[i][j - 1] + start, edit[i][j - 1] + extend)
    ops: list[str] = []
    i, j = n, m
    in_edit = edit[n][m] < same[n][m]
    while i or j:
        if not in_edit:
            ops.append("=")
            here = same[i][j]
            i, j = i - 1, j - 1
            in_edit = same[i][j] != here
            continue
        here = edit[i][j]
        for di, dj, op in ((1, 1, "X"), (1, 0, "D"), (0, 1, "I")):
            if i < di or j < dj or (op == "X" and ref[i - 1] == alt[j - 1]):
                continue
            if edit[i - di][j - dj] + extend == here:
                in_edit = True
            elif same[i - di][j - dj] + start == here:
                in_edit = False
            else:
                continue
            ops.append(op)
            i, j = i - di, j - dj
            break
    return opcodes_from_ops(ops)


@pytest.mark.parametrize("use_rapidfuzz", [True, False])
@pytest.mark.parametrize("aligner", ["_align_edits", "_align"])
def test_banded_alignment_equals_full_alignment(aligner, use_rapidfuzz, monkeypatch):
    """each banded alignment gives the same alignment as its unbanded version, with or
    without rapidfuzz"""
    # pylint: disable=protected-access
    if use_rapidfuzz and extractor_module._edit_distance is None:
        pytest.skip("rapidfuzz not installed")
    if not use_rapidfuzz:
        monkeypatch.setattr(extractor_module, "_edit_distance", None)
    banded = getattr(extractor_module, aligner)
    full = full_alignment_edits if aligner == "_align_edits" else full_alignment
    rng = random.Random(6)
    for n in range(CASES):
        ref = "".join(rng.choices("ACGT" if n % 2 else "AT", k=rng.randint(1, 60)))
        alt = mutate(rng, ref)
        assert banded(ref, alt) == full(ref, alt), (ref, alt)


def test_round_trip_without_rapidfuzz(monkeypatch):
    """without rapidfuzz (distance and opcodes), descriptions still reproduce the variant"""
    monkeypatch.setattr(extractor_module, "_edit_distance", None)
    monkeypatch.setattr(extractor_module, "_opcodes", None)
    for kind, ref, alt, offset, merge in nucleotide_cases(7):
        called = extract_variant_string(kind + ".", ref, alt, offset=offset, merge_one_nt=merge)
        assert apply_nucleotide(called, ref, offset) == alt, (ref, alt, offset, called)


def _edits(opcodes):
    """number of edits an alignment uses: a changed opcode costs the longer of its two spans"""
    return sum(max(op.i2 - op.i1, op.j2 - op.j1) for op in opcodes if op.tag != "equal")


def test_rapidfuzz_opcodes_are_optimal():
    """rapidfuzz's opcodes use as few edits as _align_edits, and the changes they give rebuild
    the variant (the tie-breaking may differ from _align_edits)"""
    # pylint: disable=protected-access
    if extractor_module._opcodes is None:
        pytest.skip("rapidfuzz not installed")
    rng = random.Random(15)
    for n in range(CASES):
        ref = "".join(rng.choices("ACGT" if n % 2 else "AT", k=rng.randint(1, 80)))
        alt = mutate(rng, ref)
        ours = extractor_module._align_edits(ref, alt)
        theirs = [extractor_module.Opcode(*op) for op in extractor_module._opcodes(ref, alt)]
        assert _edits(ours) == _edits(theirs), (ref, alt)
        assert _rebuild(ref, alt, extractor_module._blocks_from_opcodes(theirs, 0)) == alt, (ref, alt)


def _rebuild(ref, alt, blocks):
    """the variant sequence that a list of blocks gives (each block: ref range, alt range)"""
    rebuilt, pos = [], 0
    for start, end, a_start, a_end in blocks:
        rebuilt.append(ref[pos:start] + alt[a_start:a_end])
        pos = end
    return "".join(rebuilt) + ref[pos:]


def _plain_distance(x, y):
    """the Levenshtein distance by dynamic programming (independent of the extractor)"""
    row = list(range(len(y) + 1))
    for i, xc in enumerate(x, 1):
        prev, row = row, [i] + [0] * len(y)
        for j, yc in enumerate(y, 1):
            row[j] = min(prev[j - 1] + (xc != yc), prev[j] + 1, row[j - 1] + 1)
    return row[-1]


def test_rapidfuzz_path_with_stand_ins(monkeypatch):
    """the rapidfuzz path, with stand-ins for rapidfuzz (difflib's opcodes and the exact edit
    distance), so that it is covered and tested in environments without rapidfuzz"""
    # pylint: disable=protected-access
    monkeypatch.setattr(
        extractor_module, "_opcodes", lambda r, a: difflib.SequenceMatcher(None, r, a, autojunk=False).get_opcodes()
    )
    monkeypatch.setattr(extractor_module, "_edit_distance", lambda r, a, score_cutoff=None: _plain_distance(r, a))
    rng = random.Random(16)
    for n in range(CASES):
        ref = "".join(rng.choices("ACGT" if n % 2 else "AT", k=rng.randint(1, 80)))
        alt = mutate(rng, ref)
        blocks = extractor_module._blocks(ref, alt, False)
        assert _rebuild(ref, alt, blocks) == alt, (ref, alt)
    monkeypatch.setattr(extractor_module, "_edit_distance", lambda r, a, score_cutoff=None: 10_000)
    # (a region of this length can be too different: at most 2 * 2500 edits do not fit the cell limit)
    with pytest.raises(extractor_module._RegionTooDifferent):
        extractor_module._align_region("ACGT" * 625, "TGCA" * 625)


def _long_coding_pair(rng, codons_max):
    """an open reading frame of up to codons_max codons, and a copy with 1-3 in-frame changes
    (substitutions, codon deletions and insertions, duplications, stops) anywhere in it"""
    body = [rng.choice(SENSE_CODONS) for _ in range(rng.randint(2, codons_max))]
    ref = "ATG" + "".join(body) + rng.choice(["TAA", "TAG", "TGA"])
    alt = list(ref)
    for _ in range(rng.randint(1, 3)):
        i = rng.randrange(3, max(4, len(alt) - 3))
        i -= i % 3
        op = rng.random()
        if op < 0.4:
            alt[i : i + 3] = list(rng.choice(SENSE_CODONS + ["TAA"]))
        elif op < 0.6:
            del alt[i : i + 3 * rng.randint(1, 2)]
        elif op < 0.8:
            alt[i:i] = list(rng.choice(SENSE_CODONS))
        else:
            alt[i:i] = alt[i : i + 3]  # a duplicated codon
    return ref, "".join(alt) or "ATG"


def test_protein_window_agrees_with_the_whole_translation():
    """wherever the protein window gives a description, it is the whole translation's description"""
    # pylint: disable=protected-access
    rng = random.Random(17)
    windowed = 0
    for _ in range(CASES):
        ref, alt = _long_coding_pair(rng, 400)
        window = extractor_module._protein_window(ref, alt, 0, False, extractor_module.MIN_COPY_LENGTH_AA)
        if window is not None:
            windowed += 1
            whole = extractor_module._Protein(ref, alt, 0, False, extractor_module.MIN_COPY_LENGTH_AA).variants()
            assert window == whole, (ref, alt, window, whole)
    assert windowed > CASES // 4  # the window is used for a good share of in-frame pairs


def _stand_in_distance(monkeypatch):
    """the exact edit distance as the stand-in for rapidfuzz's, so these tests need no rapidfuzz"""
    monkeypatch.setattr(extractor_module, "_edit_distance", lambda r, a, score_cutoff=None: _plain_distance(r, a))


def test_diagonal_opcodes_equal_align_edits(monkeypatch):
    """where the diagonal is found without alignment, it is the alignment _align_edits gives (in
    particular with neighbouring residues swapped, where an insertion and a deletion tie)"""
    # pylint: disable=protected-access
    _stand_in_distance(monkeypatch)
    rng = random.Random(21)
    found = 0
    for n in range(CASES):
        alphabet = "AT" if n % 2 else "ACGT"
        ref = "".join(rng.choices(alphabet, k=rng.randint(2, 90)))
        alt = list(ref)
        for _ in range(rng.randint(0, 6)):
            i = rng.randrange(len(ref) - 1)
            if rng.random() < 0.7:
                alt[i] = rng.choice(alphabet)
            else:
                alt[i], alt[i + 1] = alt[i + 1], alt[i]
        alt = "".join(alt)
        diagonal = extractor_module._diagonal_opcodes(ref, alt)
        if diagonal is not None:
            found += 1
            assert diagonal == extractor_module._align_edits(ref, alt), (ref, alt)
    assert found > CASES // 4


def test_diagonal_opcodes_not_used_when_not_the_alignment(monkeypatch):
    """None for equal sequences, a different length, many differences, fewer edits with an
    insertion and a deletion, or a band too large for _align_edits"""
    # pylint: disable=protected-access
    diagonal = extractor_module._diagonal_opcodes
    _stand_in_distance(monkeypatch)
    assert diagonal("ACGT" * 5, "ACGT" * 5) is None
    assert diagonal("ACGT" * 5, "ACGT" * 5 + "A") is None
    assert diagonal("A" * 40, "AC" * 20) is None  # more differences than MAX_DIAGONAL_MISMATCHES
    rotated = "ACGTTGCAAC" * 2
    assert diagonal(rotated, rotated[1:] + rotated[0]) is None  # two edits, but many differences
    assert diagonal("ACGTACGTAC", "ACGTACGTAA") is not None  # a change in the last place
    monkeypatch.setattr(extractor_module, "MAX_ALIGNMENT_CELLS", 100)
    assert diagonal("ACGT" * 10, "ACGT" * 9 + "TTTT") is None
    monkeypatch.setattr(extractor_module, "_edit_distance", None)
    assert diagonal("ACGT", "ACGA") is None


def test_long_similar_region_is_not_too_different(monkeypatch):
    """a region of 2500 residues is aligned when its edit distance is small, though the largest
    distance it could have would not fit the cell limit"""
    # pylint: disable=protected-access
    monkeypatch.setattr(
        extractor_module, "_opcodes", lambda r, a: difflib.SequenceMatcher(None, r, a, autojunk=False).get_opcodes()
    )
    monkeypatch.setattr(extractor_module, "_edit_distance", lambda r, a, score_cutoff=None: 1)
    rng = random.Random(33)
    ref = "".join(rng.choices("ACGT", k=2500))
    alt = ref[:1000] + ("A" if ref[1000] != "A" else "C") + ref[1001:]
    opcodes = extractor_module._align_region(ref, alt)
    assert _rebuild(ref, alt, extractor_module._blocks_from_opcodes(opcodes, 0)) == alt


def _table_substrings(x, y, minimum):
    """the maximal common substrings of x and y by the table of common suffix lengths"""
    runs = [[0] * (len(y) + 1) for _ in range(len(x) + 1)]
    found = []
    for p in range(1, len(x) + 1):
        for q in range(1, len(y) + 1):
            if x[p - 1] == y[q - 1]:
                runs[p][q] = runs[p - 1][q - 1] + 1
    for p in range(1, len(x) + 1):
        for q in range(1, len(y) + 1):
            if runs[p][q] >= minimum and (p == len(x) or q == len(y) or runs[p + 1][q + 1] == 0):
                found.append((runs[p][q], p, q))
    return found


def test_maximal_common_substrings_equal_the_table():
    """the maximal common substrings found from the places they start are those of the table"""
    # pylint: disable=protected-access
    rng = random.Random(27)
    for n in range(CASES):
        alphabet = "AT" if n % 2 else "ACGT"
        x = "".join(rng.choices(alphabet, k=rng.randint(0, 25)))
        y = "".join(rng.choices(alphabet, k=rng.randint(0, 25)))
        found = extractor_module._maximal_common_substrings(x, y)
        assert sorted(found) == sorted(_table_substrings(x, y, extractor_module.MIN_INVERSION_LENGTH)), (x, y)


def test_long_region_uses_diagonal(monkeypatch):
    """a region too long for rapidfuzz's alignment, with only substitutions, is found without alignment"""
    # pylint: disable=protected-access
    monkeypatch.setattr(extractor_module, "_opcodes", lambda ref, alt: pytest.fail("not for a long region"))
    monkeypatch.setattr(
        extractor_module, "_edit_distance", lambda r, a, score_cutoff=None: sum(x != y for x, y in zip(r, a))
    )
    rng = random.Random(5)
    ref = "".join(rng.choices("ACGT", k=extractor_module.RAPIDFUZZ_MAX_REGION + 500))
    alt = list(ref)
    for i in (10, 700, 701, 3000):
        alt[i] = "A" if ref[i] != "A" else "C"
    alt = "".join(alt)
    opcodes = extractor_module._align_region(ref, alt)
    assert opcodes == extractor_module._diagonal_opcodes(ref, alt)
    assert [op.tag for op in opcodes] == ["equal", "replace", "equal", "replace", "equal", "replace", "equal"]
