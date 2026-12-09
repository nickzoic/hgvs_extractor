"""Apply an HGVS nucleotide description to a reference sequence: the reverse of the extractor.

Only the descriptions that :func:`hgvs_extractor.extract_variant_string` writes are supported, and
only those that say exactly what the variant sequence is.  Anything else is an error, rather than
a guess: other kinds of description, uncertain ones (``?``, ``(...)``, ``N`` in an inserted
sequence), and anything that does not make sense for this reference.
"""

import re
from typing import NamedTuple

from .extractor import reverse_complement


class ReferenceMismatchError(ValueError):
    """The description does not fit the reference sequence: a position outside it, or a reference
    base that is not the one the description says"""


_COORD = r"-?[1-9]\d*"
_DESCRIPTION = re.compile(r"(?:\S+:)?(?P<kind>[a-z])\.(?P<body>\S+)")
_EDIT = re.compile(
    rf"(?P<start>{_COORD})(?:_(?P<end>{_COORD}))?"
    rf"(?:(?P<substitution>[A-Za-z]>[A-Za-z])|(?P<operation>del|dup|inv)"
    rf"|(?P<insertion>ins|delins)(?:(?P<copy_start>{_COORD})_(?P<copy_end>{_COORD})(?P<copy_inverted>inv)?"
    rf"|(?P<sequence>[A-Za-z]+)))"
)


class _Edit(NamedTuple):
    """replacement of reference[start:end] by text (start == end for an insertion)"""

    start: int
    end: int
    text: str


class _Applier:
    """applies the changes of one description to one reference sequence"""

    def __init__(self, kind: str, ref: str, offset: int):
        self.kind, self.ref, self.offset = kind, ref, offset
        self.rna = kind == "r"

    def index(self, coordinate: str) -> int:
        """0-based index into the reference of an HGVS coordinate; c. and r. numbering has no
        position 0, so it jumps from -1 to 1 when the reference starts at or before 0"""
        coord, first = int(coordinate), self.offset + 1
        if self.kind in "cr" and first <= 0 < coord:
            coord -= 1
        index = coord - first
        if not 0 <= index < len(self.ref):
            raise ReferenceMismatchError(f"Position {coordinate} is outside the reference sequence")
        return index

    def bases(self, text: str, what: str, *, reference: bool = False) -> str:
        """the bases of a sequence written in the description (RNA: lowercase, U), as uppercase DNA;
        N is only possible for the reference base of a substitution"""
        allowed = ("acgu" if self.rna else "ACGT") + (("n" if self.rna else "N") if reference else "")
        if not text or set(text) - set(allowed):
            raise ValueError(f"Unsupported {what} {text!r}: only {allowed} are supported")
        return text.upper().replace("U", "T")

    def edit(self, text: str) -> _Edit:
        """one change, e.g. '5A>T', '3_4insGG', '7_9dup'"""
        m = _EDIT.fullmatch(text)
        if not m:
            raise ValueError(f"Unsupported description {text!r}")
        start = self.index(m["start"])
        if m["end"] is None:
            end = start
        else:
            end = self.index(m["end"])
            if end <= start:
                raise ValueError(f"Positions out of order in {text!r}")
        if m["substitution"]:
            if m["end"] is not None:
                raise ValueError(f"Unsupported description {text!r}")
            was = self.bases(m["substitution"][0], "reference base", reference=True)
            now = self.bases(m["substitution"][2], "variant base")
            if was == now:
                raise ValueError(f"No change in {text!r}")
            if self.ref[start] != was:
                raise ReferenceMismatchError(f"{text}: the reference base is {self.ref[start]}")
            return _Edit(start, start + 1, now)
        if m["operation"] == "del":
            return _Edit(start, end + 1, "")
        if m["operation"] == "dup":
            return _Edit(start, end + 1, self.ref[start : end + 1] * 2)
        if m["operation"] == "inv":
            if m["end"] is None:
                raise ValueError(f"Unsupported description {text!r}")
            return _Edit(start, end + 1, reverse_complement(self.ref[start : end + 1]))
        if m["insertion"] == "ins":
            if m["end"] is None or end != start + 1:
                raise ValueError(f"An insertion must be between two adjacent positions: {text!r}")
            start = end
        else:
            end += 1
        if m["sequence"]:
            return _Edit(start, end, self.bases(m["sequence"], "inserted sequence"))
        copy_start, copy_end = self.index(m["copy_start"]), self.index(m["copy_end"])
        if copy_end <= copy_start:
            raise ValueError(f"Positions out of order in {text!r}")
        copy = self.ref[copy_start : copy_end + 1]
        return _Edit(start, end, reverse_complement(copy) if m["copy_inverted"] else copy)

    def apply(self, body: str) -> str:
        """the reference with the changes of a description (after its prefix) made"""
        if body == "=":
            return self.ref
        if body.startswith("["):
            if not body.endswith("]") or body.count(";") < 1:
                raise ValueError(f"Unsupported description {body!r}: an allele has two or more changes")
            texts = body[1:-1].split(";")
        else:
            texts = [body]
        edits = [self.edit(text) for text in texts]
        pieces, done = [], 0
        for k, edit in enumerate(edits):
            # an inversion can follow another change directly, but nothing overlaps, and two
            # insertions at one point would not have an order
            if edit.start < done or (k and edit.start == edit.end == edits[k - 1].start == edits[k - 1].end):
                raise ValueError(f"Changes must be in order and not overlap: {body!r}")
            pieces += [self.ref[done : edit.start], edit.text]
            done = edit.end
        return "".join(pieces) + self.ref[done:]


def apply_variant_string(description: str, ref_seq: str, offset: int = 0, minus_strand: bool = False) -> str:
    """The variant sequence described by an HGVS description of a change to ref_seq.

    This reverses extract_variant_string, with the same ref_seq, offset and minus_strand, and
    supports the descriptions that writes: substitutions, deletions, duplications, insertions
    (of a sequence or of a copy of part of the reference), inversions, deletion-insertions and
    alleles of those (``g.[3dup;7A>T]``), and ``g.=`` for no change, with the coordinate types
    g., c., n., m., o. and r. and an optional reference label (``NM_004006.2:c.20_23dup``).
    Anything else raises ValueError: other kinds of description, such as protein or intronic ones,
    uncertain ones, or ones that are not written the way the extractor writes them.  A
    description that does not fit ref_seq raises ReferenceMismatchError, which is a ValueError.

    ref_seq:      DNA or RNA (any case, U or T)
    offset:       coordinate of the first base of ref_seq, minus 1 (c. and r. numbering skips
                  position 0, other coordinates start at 1, so offset must not be negative)
    minus_strand: the description is of the reverse complement of ref_seq, and so is the result

    The result is uppercase DNA, as the extractor works with it, whatever the kind of description.
    A reference N is carried over into the result where the change keeps that base.

    >>> apply_variant_string("c.2077delinsATA", "CATGACA", offset=2073)
    'CATATAACA'
    >>> apply_variant_string("g.[3dup;7A>T]", "GATTACA")
    'GATTTACT'
    >>> apply_variant_string("g.17_18ins5_16", "ATCGATCGATCGATCGAGGGTCCC")
    'ATCGATCGATCGATCGAATCGATCGATCGGGGTCCC'
    """
    if not isinstance(description, str):
        raise TypeError("The description must be a string")
    m = _DESCRIPTION.fullmatch(description)
    if not m:
        raise ValueError(f"Unsupported description {description!r}")
    kind = m["kind"]
    if kind == "p":
        raise ValueError("Protein descriptions are not supported, only nucleotide ones")
    if kind not in "gcnmor":
        raise ValueError(f"Unsupported coordinate type {kind}.")
    if offset < 0 and kind not in "cr":
        raise ValueError(f"Negative offset: {kind}. coordinates start at 1")
    ref = ref_seq.strip().upper().replace("U", "T")
    if not ref or set(ref) - set("ACGTN"):
        raise ValueError("Invalid reference sequence")
    if minus_strand:
        ref = reverse_complement(ref)
    alt = _Applier(kind, ref, offset).apply(m["body"])
    return reverse_complement(alt) if minus_strand else alt
