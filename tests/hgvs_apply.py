"""Apply HGVS descriptions to a reference sequence.

Written independently of hgvs_extractor, so tests can check that an extracted description
reproduces the variant sequence rather than comparing against the extractor's own logic.
"""

import re

from hgvs_extractor import translate

COMPLEMENT = str.maketrans("ACGT", "TGCA")

AA1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G",
    "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S",
    "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V", "Ter": "*", "Xaa": "X",
}  # fmt: skip


def norm(seq: str) -> str:
    """RNA or DNA -> uppercase DNA"""
    return seq.upper().replace("U", "T")


def revcomp(seq: str) -> str:
    """reverse complement of uppercase DNA"""
    return seq[::-1].translate(COMPLEMENT)


def split_allele(description: str) -> tuple[str, list[str]]:
    """'g.[3dup;5del]' -> ('g.', ['3dup', '5del'])"""
    prefix, body = description[:2], description[2:]
    return prefix, body[1:-1].split(";") if body.startswith("[") else [body]


def apply_nucleotide(description: str, ref: str, offset: int = 0) -> str:
    """Apply a nucleotide description ("g.5del", "c.[3dup;5del]", ...) to ref, whose first
    base has coordinate offset + 1 (c. and r. numbering skips position 0); returns DNA."""
    prefix, edits = split_allele(description)
    skip_zero = prefix in ("c.", "r.") and offset + 1 <= 0
    original = seq = norm(ref)
    if edits == ["="]:
        return seq

    def idx(pos: str) -> int:
        p = int(pos)
        if skip_zero and p > 0:
            p -= 1
        return p - offset - 1

    def first_position(edit: str) -> int:
        m = re.match(r"-?\d+", edit)
        assert m, f"cannot apply {edit}"
        return idx(m.group())

    # apply 3' to 5' so positions stay valid
    for edit in sorted(edits, key=first_position, reverse=True):
        if m := re.fullmatch(r"(-?\d+)([ACGTUNacgtun])>([ACGTUNacgtun])", edit):
            i = idx(m.group(1))
            assert seq[i] == norm(m.group(2)), f"{edit}: reference base is {seq[i]}"
            seq = seq[:i] + norm(m.group(3)) + seq[i + 1 :]
            continue
        m = re.fullmatch(r"(-?\d+)(?:_(-?\d+))?(delins|del|dup|inv|ins)(.*)", edit)
        assert m, f"cannot apply {edit}"
        start = idx(m.group(1))
        end = idx(m.group(2)) if m.group(2) else start
        op, arg = m.group(3), m.group(4)
        if ref_range := re.fullmatch(r"(-?\d+)_(-?\d+)(inv)?", arg):  # inserted copy of reference
            arg = original[idx(ref_range.group(1)) : idx(ref_range.group(2)) + 1]
            if ref_range.group(3):
                arg = revcomp(arg)
        arg = norm(arg)
        if op == "del":
            seq = seq[:start] + seq[end + 1 :]
        elif op == "dup":
            seq = seq[: end + 1] + seq[start : end + 1] + seq[end + 1 :]
        elif op == "inv":
            seq = seq[:start] + revcomp(seq[start : end + 1]) + seq[end + 1 :]
        elif op == "delins":
            seq = seq[:start] + arg + seq[end + 1 :]
        else:  # ins between start and end (= start + 1)
            seq = seq[: start + 1] + arg + seq[start + 1 :]
    return seq


def apply_protein(description: str, protein: str) -> str:
    """Apply an in-frame protein description ("p.Trp4del", "p.[Gly3Ala;Ser5del]", ...) to a
    one-letter protein sequence starting at residue 1.  An extension (Ter5GlnextTer2) ends
    the result with "?": the rest of the extended protein is not part of the description."""
    _, edits = split_allele(description)

    def idx(residue: str) -> int:
        return int(re.search(r"\d+", residue).group()) - 1  # type: ignore[union-attr]

    def residues(text: str) -> str:
        if m := re.fullmatch(r"([A-Z][a-z]{2}\d+)_([A-Z][a-z]{2}\d+)", text):  # copy of reference
            return protein[idx(m.group(1)) : idx(m.group(2)) + 1]
        return "".join(AA1[t] for t in re.findall(r"[A-Z][a-z]{2}", text))

    seq = list(protein)
    for edit in sorted(edits, key=idx, reverse=True):
        if m := re.fullmatch(r"Ter(\d+)([A-Z][a-z]{2})extTer(\d+|\?)", edit):
            # stop codon changed: the protein continues; "?" marks the unknown continuation
            start = idx(edit)
            assert protein[start] == "*", f"{edit}: reference residue is {protein[start]}"
            seq[start:] = [AA1[m.group(2)], "?"]
            continue
        m = re.fullmatch(r"([A-Z][a-z]{2}\d+)(?:_([A-Z][a-z]{2}\d+))?(delins|del|dup|ins|=)?(.*)", edit)
        assert m, f"cannot apply {edit}"
        start = idx(m.group(1))
        end = idx(m.group(2)) if m.group(2) else start
        assert AA1[m.group(1)[:3]] == protein[start], f"{edit}: reference residue is {protein[start]}"
        op, arg = m.group(3), m.group(4)
        if op == "del":
            seq[start : end + 1] = []
        elif op == "dup":
            seq[end + 1 : end + 1] = seq[start : end + 1]
        elif op == "ins":
            seq[start + 1 : start + 1] = residues(arg)
        elif op == "delins":
            seq[start : end + 1] = residues(arg)
        elif op is None:  # substitution
            seq[start] = AA1[arg]
    return "".join(seq)


def check_protein(ref: str, alt: str, extracted: str) -> None:
    """assert that a protein description is consistent with the two coding sequences"""
    ref_p, alt_p = translate(ref), translate(alt)
    shift = len(alt) - len(ref)
    context = (ref, alt, extracted, ref_p, alt_p)
    if extracted == "p.=":
        assert ref_p == alt_p, context
    elif extracted == "p.?":  # change beyond the translated part of the given sequence
        assert not alt_p.endswith("*") or not ref_p.endswith("*"), context
    elif extracted == "p.Met1?":
        assert alt_p[:1] != "M", context
    elif m := re.fullmatch(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})fsTer(\d+|\?)", extracted):
        i = int(m.group(2)) - 1
        assert shift % 3 and ref_p[:i] == alt_p[:i] and ref_p[i] == AA1[m.group(1)], context
        assert alt_p[i] == AA1[m.group(3)] != ref_p[i], context
        stop = alt_p.find("*", i)
        assert m.group(4) == ("?" if stop < 0 else str(stop - i + 1)), context
    elif "ext" in extracted:  # extension, possibly with other changes before it
        got = apply_protein(extracted, ref_p)
        assert got.endswith("?") and alt_p.startswith(got[:-1]), context
        tail = re.search(r"extTer(\d+|\?)", extracted).group(1)  # type: ignore[union-attr]
        stop = alt_p.find("*")
        assert tail == ("?" if stop < 0 else str(stop - len(got) + 2)), context
    else:
        got = apply_protein(extracted, ref_p)
        got = got[: got.index("*") + 1] if "*" in got else got
        assert got == alt_p, context
        # nonsense: when the first changed residue is a stop, the description says so
        first = next((k for k, (x, y) in enumerate(zip(ref_p, alt_p)) if x != y), None)
        if first is not None and alt_p[first] == "*":
            three = {v: k for k, v in AA1.items()}
            assert extracted == f"p.{three[ref_p[first]]}{first + 1}Ter", context


def opcodes_from_ops(ops):
    """Independent check: operations (in reverse order: "=", "X", "D", "I") as opcodes in forward
    order, one per run of matches and one per run of changes, the way rapidfuzz gives them."""
    from collections import namedtuple  # pylint: disable=import-outside-toplevel

    Opcode = namedtuple("Opcode", "tag i1 i2 j1 j2")
    forward = list(reversed(ops))
    opcodes, i, j, pos = [], 0, 0, 0
    while pos < len(forward):
        equal = forward[pos] == "="
        end = pos
        while end < len(forward) and (forward[end] == "=") == equal:
            end += 1
        chunk = forward[pos:end]
        di = len(chunk) - chunk.count("I")
        dj = len(chunk) - chunk.count("D")
        if equal:
            tag = "equal"
        elif di and dj:
            tag = "replace"
        else:
            tag = "delete" if di else "insert"
        opcodes.append(Opcode(tag, i, i + di, j, j + dj))
        i, j, pos = i + di, j + dj, end
    return opcodes
