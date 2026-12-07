# pylint: disable=too-many-lines
"""Extract HGVS variant descriptions from a reference and a variant nucleotide sequence.

>>> extract_variant_string("g.", "TGTGATTCT", "TGTGTTCT", offset=33344586)
'g.33344591del'
>>> extract_variant_string("c.", "AGAAGTAGAGG", "AGAAGTAGATAGAGG", offset=14)
'c.20_23dup'
>>> extract_variant_string("g.", "GATTACA", "GTTTAGA")
'g.[2A>T;6C>G]'
>>> extract_variant_string("r.", "aggcucauu", "aggcgacauu", offset=770)
'r.775delinsga'
>>> extract_variant_string("p.", "ATGGATGCATACGAGATGAGG", "ATGGATGCATACGTGCATACGAGATGAGG")
'p.Glu5ValfsTer5'

Apart from its name, the signature of extract_variant_string is that of
countess_variant_caller.find_variant_string.
Follows HGVS Nomenclature 21.1 (https://hgvs-nomenclature.org/stable/), in particular:

* the 3' rule: deletions, duplications and insertions are placed as far 3' as possible;
* an insertion that is a copy of the sequence directly 5' of it is a duplication;
* changes of two or more consecutive residues are a deletion-insertion (delins);
* changes separated by one or more residues are described individually, except that two
  changes one nucleotide apart affecting one amino acid (c. and r. coordinates) are a delins;
* a delins whose inserted sequence is the reverse complement of the deleted one is an inversion.

Not supported: intronic positions (c.88+1), repeat notation (c.89_118AGC[13]), and
descriptions of uncertain positions.
"""

import heapq
import re
from typing import Any, Callable, NamedTuple, Optional

# optional, from rapidfuzz: the edit distance (used to size the alignment band; with score_cutoff
# it returns cutoff + 1 for a larger distance, and is faster for a small cutoff) and the opcodes
# of an alignment (used for short regions, where it is faster than _align_edits)
try:
    from rapidfuzz.distance import Levenshtein as _levenshtein
except ImportError:  # pragma: no cover
    _levenshtein = None  # type: ignore[assignment]
_edit_distance: Optional[Callable[..., int]] = _levenshtein.distance if _levenshtein else None
_opcodes: Optional[Callable[[str, str], Any]] = _levenshtein.opcodes if _levenshtein else None
try:  # optional: finds the common prefix and suffix of two strings in C
    from fastprefix import find_shared_prefix as _shared_prefix, find_shared_suffix as _shared_suffix
except ImportError:  # pragma: no cover
    _shared_prefix = _shared_suffix = None  # type: ignore[assignment]


class Opcode(NamedTuple):
    """One step of an alignment, as rapidfuzz gives them: tag is "equal", "replace", "delete" or
    "insert", and ref[i1:i2] is aligned with alt[j1:j2]."""

    tag: str
    i1: int
    i2: int
    j1: int
    j2: int


# Regions up to this long are aligned with rapidfuzz when it is installed. Measured: rapidfuzz is
# faster than _align_edits for every region of up to 3000 bases tested (1, 3 and 10 changes), and
# 2.7 times faster for a 300 bp read with three changes. Longer regions depend on the number of
# changes, and _align_edits (which skips unchanged stretches) is faster for long regions with
# few changes, so those use _align_edits. The two break ties differently, so descriptions can
# differ according to whether rapidfuzz is installed.
RAPIDFUZZ_MAX_REGION = 3000

__all__ = [
    "extract_variants",
    "extract_variant_string",
    "TooManyVariationsException",
    "reverse_complement",
    "translate",
]

# Inserted sequences at least this long are described by reference to a copy elsewhere in
# the reference sequence when one exists (e.g. g.17_18ins5_16, p.His7_Gln8insGly4_Ser6).
MIN_COPY_LENGTH_NT = 10
MIN_COPY_LENGTH_AA = 3

# Clusters of changes this close together are aligned again, keeping each change in one
# piece, and searched for inversions; up to this long; inversions from this length.
CLUSTER_GAP = 8
MAX_CLUSTER_LENGTH = 200
MIN_INVERSION_LENGTH = 2

# If aligning the changed region needs a band of more cells than this (the sequences are
# too different), it is described as one change instead.
MAX_ALIGNMENT_CELLS = 4_000_000

# The alignment band starts this wide without rapidfuzz, and is doubled until wide enough.
INITIAL_BAND_WIDTH = 4


class _RegionTooDifferent(Exception):
    """the alignment band would exceed MAX_ALIGNMENT_CELLS"""


AA3 = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu", "G": "Gly",
    "H": "His", "I": "Ile", "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser",
    "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val", "*": "Ter", "X": "Xaa",
}  # fmt: skip

_BASES = "TCAG"
_AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {
    a + b + c: _AMINO[16 * i + 4 * j + k]
    for i, a in enumerate(_BASES)
    for j, b in enumerate(_BASES)
    for k, c in enumerate(_BASES)
}  # fmt: skip # pylint: disable=line-too-long

_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


class TooManyVariationsException(ValueError):
    """Raised when the number of variations found exceeds max_mutations"""


def reverse_complement(seq: str) -> str:
    """reverse complement of an (uppercase) DNA sequence"""
    return seq.translate(_COMPLEMENT)[::-1]


def _up_to_stop(protein: str) -> str:
    """the protein up to and including its first stop (or all of it, if there is none)"""
    stop = protein.find("*")
    return protein if stop < 0 else protein[: stop + 1]


def translate(dna: str, to_stop: bool = True) -> str:
    """translate DNA to one-letter amino acids, by default stopping after the first stop codon"""
    protein = []
    for i in range(0, len(dna) - 2, 3):
        aa = CODON_TABLE.get(dna[i : i + 3], "X")
        protein.append(aa)
        if aa == "*" and to_stop:
            break
    return "".join(protein)


# --------------------------------------------------------------------------- alignment


def _initial_width(ref: str, alt: str) -> int:
    """The width to start the alignment band with: the edit distance where rapidfuzz is
    installed, first with a small cutoff (fast), then if that is passed, with the widest band
    within MAX_ALIGNMENT_CELLS (so that sequences too different are found at once)."""
    if _edit_distance is None:
        return INITIAL_BAND_WIDTH
    n, m = len(ref), len(alt)
    widest = max(1, (MAX_ALIGNMENT_CELLS // (n + 1) - abs(m - n) - 1) // 2)
    distance = _edit_distance(ref, alt, score_cutoff=min(64, widest))
    if distance > 64 and widest > 64:
        distance = _edit_distance(ref, alt, score_cutoff=widest)
    return max(1, distance)


def _opcode(equal: bool, i1: int, i2: int, j1: int, j2: int) -> Opcode:
    """The opcode for a run of matches (equal) or of changes, which is a replace, delete or insert"""
    if equal:
        return Opcode("equal", i1, i2, j1, j2)
    if i2 > i1 and j2 > j1:
        return Opcode("replace", i1, i2, j1, j2)
    return Opcode("delete" if i2 > i1 else "insert", i1, i2, j1, j2)


# A long region of the same length with only a few substitutions is found without alignment
MAX_DIAGONAL_MISMATCHES = 16


def _diagonal_opcodes(ref: str, alt: str) -> Optional[list[Opcode]]:
    """The alignment _align_edits gives for ref and alt, found without the alignment when they have
    the same length, differ in few places and have an edit distance equal to the number of places
    (so that no insertion and deletion help): the diagonal, each run of mismatches one change.
    Needs rapidfuzz for the edit distance; None if these conditions do not hold."""
    n = len(ref)
    if _edit_distance is None or len(alt) != n:
        return None
    mismatches: list[int] = []
    pos = 0
    while pos < n:
        pos += _common_length(ref[pos:], alt[pos:], n - pos, from_end=False)
        if pos < n:
            if len(mismatches) == MAX_DIAGONAL_MISMATCHES:
                return None
            mismatches.append(pos)
            pos += 1
    count = len(mismatches)
    if not count or (n + 1) * (2 * count + 1) > MAX_ALIGNMENT_CELLS:
        return None  # equal, or a band that _align_edits would not use
    if _edit_distance(ref, alt, score_cutoff=count - 1) <= count - 1:
        return None  # fewer edits are possible with an insertion and a deletion
    opcodes: list[Opcode] = []
    done = 0
    k = 0
    while k < count:
        end = k
        while end + 1 < count and mismatches[end + 1] == mismatches[end] + 1:
            end += 1
        first, last = mismatches[k], mismatches[end] + 1
        if first > done:
            opcodes.append(Opcode("equal", done, first, done, first))
        opcodes.append(Opcode("replace", first, last, first, last))
        done = last
        k = end + 1
    if done < n:
        opcodes.append(Opcode("equal", done, n, done, n))
    return opcodes


def _align_region(ref: str, alt: str) -> list[Opcode]:
    """Opcodes for a changed region: rapidfuzz's alignment for a short
    region when rapidfuzz is installed, otherwise _align_edits. A region too different to align
    in the band is one change, as for _align_edits, found from the edit distance."""
    if _opcodes is None or _edit_distance is None:
        return _align_edits(ref, alt)
    if max(len(ref), len(alt)) > RAPIDFUZZ_MAX_REGION:
        return _diagonal_opcodes(ref, alt) or _align_edits(ref, alt)
    n, m = len(ref), len(alt)
    # the edit distance is at most max(n, m); when even that fits, the region cannot be too different
    if (n + 1) * (abs(m - n) + 2 * max(n, m) + 1) > MAX_ALIGNMENT_CELLS:
        if (n + 1) * (abs(m - n) + 2 * _edit_distance(ref, alt) + 1) > MAX_ALIGNMENT_CELLS:
            raise _RegionTooDifferent
    return [Opcode(*op) for op in _opcodes(ref, alt)]


def _run_length(x: str, i: int, y: str, j: int, limit: int) -> int:
    """length of the longest common prefix of x[i:] and y[j:], at most limit: a binary search
    comparing slices"""
    low, high = 0, limit
    while low < high:
        mid = (low + high + 1) // 2
        if x[i : i + mid] == y[j : j + mid]:
            low = mid
        else:
            high = mid - 1
    return low


def _align_edits(ref: str, alt: str) -> list[Opcode]:  # pylint: disable=too-many-statements
    """Levenshtein alignment as a list of opcodes (equal, replace, delete, insert; the
    form rapidfuzz gives): the fewest edits.
    On ties a match/substitution is preferred, so changed residues stay together rather
    than becoming an insertion and a deletion.  Used for the whole changed region; clusters
    of nearby changes are then aligned again with _align (see _refine).

    Only a band of diagonals is computed: those between 0 and len(alt) - len(ref), widened
    by `width` on each side.  A path leaving the band needs more than 2 * width insertions
    and deletions, so when the distance found is at most `width` the result is the same as
    the full alignment; otherwise the band is doubled and the alignment repeated.

    Unchanged stretches are skipped: when a row of the band is c + |k - d| (c on diagonal
    d, rising by one per diagonal away from it) and ref and alt match along diagonal d, the
    rows that follow are the same row, as long as the match continues (each cell is reached
    most cheaply from its neighbour towards d).  Such rows are not computed but jumped
    over to the end of the match; their values are kept as (c, d) and used in the
    traceback, which gives the same alignment as computing every row."""
    n, m = len(ref), len(alt)
    inf = n + m + 1
    width = _initial_width(ref, alt)
    while True:
        low = min(0, m - n) - width  # column j of row i is stored at index j - i - low
        cols = max(0, m - n) + width - low + 1
        if (n + 1) * cols > MAX_ALIGNMENT_CELLS:
            raise _RegionTooDifferent
        # dist[i]: a list of the band's values, or for a skipped row (c, d, first row of the run)
        dist: list = [None] * (n + 1)
        row = dist[0] = [inf] * cols
        for j in range(0, min(m, cols + low - 1) + 1):
            row[j - low] = j
        last_row_interior = m - low - cols + 1  # rows up to here have all band cells inside alt
        i, next_check = 1, cols
        while i <= n:
            prev, row, r_char = dist[i - 1], [inf] * cols, ref[i - 1]
            dist[i] = row
            for k in range(max(0, i + low) - i - low, min(m, i + low + cols - 1) - i - low + 1):
                j = i + low + k
                if j == 0:
                    row[k] = i
                    continue
                best = prev[k] + (r_char != alt[j - 1])  # diagonal: same k in previous row
                if k + 1 < cols and prev[k + 1] + 1 < best:  # from above: (i-1, j)
                    best = prev[k + 1] + 1
                if k and row[k - 1] + 1 < best:  # from the left: (i, j-1)
                    best = row[k - 1] + 1
                row[k] = best
            if i >= next_check and 1 - low <= i < last_row_interior:
                next_check = i + cols
                c = min(row)
                d = row.index(c)
                canonical = [c + abs(k - d) for k in range(cols)]
                if row == canonical:
                    end = i + _run_length(ref, i, alt, i + low + d, min(n, last_row_interior) - i)
                    if end > i:  # rows i + 1 to end are the same as row i
                        dist[i + 1 : end] = [(c, d, i + 1)] * (end - i - 1)
                        dist[end] = canonical
                        i = end
            i += 1
        if dist[n][m - n - low] <= width or width >= n + m:
            break
        width *= 2

    def get(i: int, j: int) -> int:
        k, row = j - i - low, dist[i]
        return inf if not 0 <= k < cols else row[k] if isinstance(row, list) else row[0] + abs(k - row[1])

    # Traced back from the end: a run of matches or of changes ends at (end_i, end_j) and is
    # complete, starting at (i, j), when a step of the other kind follows.
    opcodes: list[Opcode] = []
    i, j = n, m
    end_i, end_j = n, m
    run: Optional[bool] = None  # whether the run is of matches; None before the first step
    while i or j:
        entry = dist[i]
        if isinstance(entry, tuple) and j - i - low == entry[1]:  # on the matching diagonal of a skipped run
            equal, di, dj = True, i - entry[2] + 1, i - entry[2] + 1
        else:
            here = get(i, j)
            if i and j and here == get(i - 1, j - 1) + (ref[i - 1] != alt[j - 1]):
                equal, di, dj = ref[i - 1] == alt[j - 1], 1, 1
            elif i and here == get(i - 1, j) + 1:
                equal, di, dj = False, 1, 0
            else:
                equal, di, dj = False, 0, 1
        if equal is not run:
            if run is not None:
                opcodes.append(_opcode(run, i, end_i, j, end_j))
            run, end_i, end_j = equal, i, j
        i, j = i - di, j - dj
    if run is not None:
        opcodes.append(_opcode(run, 0, end_i, 0, end_j))
    opcodes.reverse()
    return opcodes


def _align(ref: str, alt: str) -> list[Opcode]:  # pylint: disable=too-many-statements
    """Alignment of ref and alt as opcodes (equal, replace, delete, insert; the form
    rapidfuzz gives).

    Minimizes edits plus changes (runs of edits), an affine gap cost where starting a change
    costs one more than continuing it, then edits: so that e.g. a deletion is not split in
    two around a matching base, and a stretch of many small changes may be one larger
    change.  Remaining ties prefer a match or substitution, so changed residues stay
    together rather than becoming an insertion and a deletion.  The cost of a path is
    (edits + changes) * k + edits; the two states record whether the last operation was a
    match ("=") or an edit.  Used for clusters of nearby changes (see _refine).

    Only a band of diagonals is computed: those between 0 and len(alt) - len(ref), widened
    by `width` on each side.  A path leaving the band needs more than 2 * width insertions
    and deletions, so when the edits plus changes found are at most 2 * width + 2 the result
    is the same as the full alignment; otherwise the band is doubled and the alignment
    repeated."""
    n, m = len(ref), len(alt)
    k = n + m + 2  # more than any number of edits
    extend, start = k + 1, 2 * k + 1  # the cost of an edit continuing or starting a change
    inf = 3 * (n + m + 1) * k
    width = _initial_width(ref, alt)
    while True:
        low = min(0, m - n) - width  # column j of row i is stored at index j - i - low
        cols = max(0, m - n) + width - low + 1
        if (n + 1) * cols > MAX_ALIGNMENT_CELLS:
            raise _RegionTooDifferent
        # rows have a cell of inf either side (index c + 1 for column c), so that the neighbours of
        # the first and last cells need no check
        same = [[inf] * (cols + 2) for _ in range(n + 1)]  # last operation a match (or the start)
        edit = [[inf] * (cols + 2) for _ in range(n + 1)]  # last operation an edit
        same[0][1 - low] = 0
        for j in range(1, min(m, cols + low - 1) + 1):
            edit[0][j - low + 1] = start + (j - 1) * extend
        for i in range(1, n + 1):
            s_prev, e_prev, s_row, e_row, r_char = same[i - 1], edit[i - 1], same[i], edit[i], ref[i - 1]
            first = max(0, i + low) - i - low  # the first and last+1 columns of the band in this row
            stop = min(m, i + low + cols - 1) - i - low + 1
            # (the band is never empty: it holds column min(i, m) of every row)
            j = i + low + first  # the column of alt of the first cell
            if j == 0:  # before the first residue of alt: only deletions lead here
                e_row[first + 1] = start + (i - 1) * extend
                first += 1
                j = 1
            # (comparisons rather than min(): this loop is where the time goes)
            for u, a_char in enumerate(alt[j - 1 : j - 1 + stop - first], first + 1):
                if r_char == a_char:  # a match: same c in the previous row
                    s_row[u] = s_prev[u] if s_prev[u] < e_prev[u] else e_prev[u]
                    best = inf
                else:
                    best, other = s_prev[u] + start, e_prev[u] + extend
                    best = other if other < best else best
                other = s_prev[u + 1] + start  # from above: (i-1, j), a deletion
                best = other if other < best else best
                other = e_prev[u + 1] + extend
                best = other if other < best else best
                other = s_row[u - 1] + start  # from the left: (i, j-1), an insertion
                best = other if other < best else best
                other = e_row[u - 1] + extend
                best = other if other < best else best
                e_row[u] = best
        if min(same[n][m - n - low + 1], edit[n][m - n - low + 1]) // k <= 2 * width + 2 or width >= n + m:
            break
        width *= 2

    def get(table: list[list[int]], i: int, j: int) -> int:
        c = j - i - low
        return table[i][c + 1] if 0 <= c < cols else inf

    # Traced back from the end: a run of matches or of changes ends at (end_i, end_j) and is
    # complete, starting at (i, j), when a step of the other kind follows.
    opcodes: list[Opcode] = []
    i, j = n, m
    end_i, end_j = n, m
    run: Optional[bool] = None  # whether the run is of matches; None before the first step
    in_edit = get(edit, n, m) < get(same, n, m)
    while i or j:
        if not in_edit:  # a match
            equal, di, dj = True, 1, 1
            in_edit = get(same, i - 1, j - 1) != get(same, i, j)
        else:
            # an edit: a substitution if it gives this cost, else a deletion, else an insertion;
            # the previous state continues the change if that gives this cost, else starts it
            here = get(edit, i, j)

            def reaches(di: int, dj: int) -> bool:
                return here in (get(edit, i - di, j - dj) + extend, get(same, i - di, j - dj) + start)

            equal = False
            if i and j and ref[i - 1] != alt[j - 1] and reaches(1, 1):
                di, dj = 1, 1
            elif i and reaches(1, 0):
                di, dj = 1, 0
            else:
                di, dj = 0, 1
            in_edit = get(edit, i - di, j - dj) + extend == here
        if equal is not run:
            if run is not None:
                opcodes.append(_opcode(run, i, end_i, j, end_j))
            run, end_i, end_j = equal, i, j
        i, j = i - di, j - dj
    if run is not None:
        opcodes.append(_opcode(run, 0, end_i, 0, end_j))
    opcodes.reverse()
    return opcodes


def _same(x: str, y: str, done: int, k: int, from_end: bool) -> bool:
    """whether the k characters after the first `done` (before the last, if from_end) agree"""
    if from_end:
        a, b = len(x) - done, len(y) - done
        return x[a - k : a] == y[b - k : b]
    return x[done : done + k] == y[done : done + k]


def _common_length(x: str, y: str, limit: int, from_end: bool) -> int:
    """length of the longest common prefix (or suffix) of x and y, at most limit: fastprefix
    when installed, otherwise _common_length_python. The same results either way."""
    if _shared_prefix is not None and _shared_suffix is not None:
        return min(_shared_suffix(x, y) if from_end else _shared_prefix(x, y), limit)
    return _common_length_python(x, y, limit, from_end)


def _common_length_python(x: str, y: str, limit: int, from_end: bool) -> int:
    """length of the longest common prefix (or suffix) of x and y, at most limit.

    A galloping search: chunks of doubling size are compared (as slices, so the comparison is
    in C) until one differs, then a binary search inside that chunk.  It copies far less text
    than a binary search over the whole length when the common part is long."""
    done, step = 0, 64
    while done < limit:
        k = min(step, limit - done)
        if not _same(x, y, done, k, from_end):
            low, high = 0, k - 1  # the chunk differs, so at most k - 1 characters agree
            while low < high:
                mid = (low + high + 1) // 2
                if _same(x, y, done, mid, from_end):
                    low = mid
                else:
                    high = mid - 1
            return done + low
        done += k
        step *= 2
    return done


def _blocks(
    ref: str, alt: str, inversions: bool, align: Optional[Callable[[str, str], list[Opcode]]] = None
) -> list[list[int]]:
    """Changed regions between ref and alt as [ref_start, ref_end, alt_start, alt_end]
    (python-style half-open ranges), in order.

    The common prefix is removed first, then the common suffix, which on its own places
    a single change at its most 3' position.  Only the remaining middle is aligned."""
    limit = min(len(ref), len(alt))
    prefix = _common_length(ref, alt, limit, from_end=False)
    suffix = _common_length(ref, alt, limit - prefix, from_end=True)
    r_mid = ref[prefix : len(ref) - suffix]
    a_mid = alt[prefix : len(alt) - suffix]
    single = [[prefix, prefix + len(r_mid), prefix, prefix + len(a_mid)]]

    if not r_mid and not a_mid:
        return []
    if not r_mid or not a_mid:
        return single
    if inversions and len(r_mid) == len(a_mid) > 1 and a_mid == reverse_complement(r_mid):
        return single

    try:
        ops = (align or _align_region)(r_mid, a_mid)
    except _RegionTooDifferent:
        return single
    return _blocks_from_opcodes(ops, prefix)


def _blocks_from_opcodes(opcodes: list[Opcode], prefix: int) -> list[list[int]]:
    """The changed regions of an alignment as [ref_start, ref_end, alt_start, alt_end], positions
    counted from prefix. Consecutive changed opcodes form one region; equal opcodes separate them."""
    regions: list[list[int]] = []
    current: Optional[list[int]] = None
    for op in opcodes:
        if op.tag == "equal":
            if current is not None:
                regions.append(current)
                current = None
        elif current is None:
            current = [op.i1, op.i2, op.j1, op.j2]
        else:
            current[1], current[3] = op.i2, op.j2
    if current is not None:
        regions.append(current)
    return [[i1 + prefix, i2 + prefix, j1 + prefix, j2 + prefix] for i1, i2, j1, j2 in regions]


def _is_inversion(ref: str, alt: str, block: list[int]) -> bool:
    """the change replaces two or more residues by their reverse complement"""
    r_start, r_end, a_start, a_end = block
    return r_end - r_start == a_end - a_start > 1 and alt[a_start:a_end] == reverse_complement(ref[r_start:r_end])


def _cost(ref: str, alt: str, blocks: list[list[int]]) -> tuple[int, int]:
    """Edits plus changes (each change also costs one, as an affine gap penalty does), then
    edits.  Edits: two for an inversion (one for each breakpoint), otherwise the most of the
    deleted and inserted residues (a change contains no matching residues)."""
    edits = sum(2 if _is_inversion(ref, alt, b) else max(b[1] - b[0], b[3] - b[2]) for b in blocks)
    return edits + len(blocks), edits


def _offset_blocks(ref: str, alt: str, r_start: int, a_start: int) -> list[list[int]]:
    """_blocks of ref and alt aligned with _align, with positions moved by r_start and a_start"""
    return [[b[0] + r_start, b[1] + r_start, b[2] + a_start, b[3] + a_start] for b in _blocks(ref, alt, True, _align)]


def _side_bound(ref: str, alt: str) -> tuple[int, int]:
    """A lower bound of _cost for the changes from ref to alt: (edits + changes, edits).
    Edits are at least the difference in length, or 1: not the edit distance, as any change
    can be an inversion, which counts 2 edits however long it is."""
    if ref == alt:
        return 0, 0
    edits = max(1, abs(len(ref) - len(alt)))
    return edits + 1, edits


def _maximal_common_substrings(x: str, y: str) -> list[tuple[int, int, int]]:
    """(length, p, q) for each maximal common substring of x and y of at least MIN_INVERSION_LENGTH:
    x[p - length:p] == y[q - length:q], and it extends neither left nor right. Found from the
    places where the first MIN_INVERSION_LENGTH characters of a substring match."""
    k = MIN_INVERSION_LENGTH
    n, m = len(x), len(y)
    found: list[tuple[int, int, int]] = []
    for p in range(n - k + 1):
        seed = x[p : p + k]
        q = y.find(seed)
        while q != -1:
            if p == 0 or q == 0 or x[p - 1] != y[q - 1]:  # the left end of a maximal substring
                length = k
                while p + length < n and q + length < m and x[p + length] == y[q + length]:
                    length += 1
                found.append((length, p + length, q + length))
            q = y.find(seed, q + 1)
    return found


def _refine_cluster(ref: str, alt: str, cluster: list[list[int]]) -> list[list[int]]:
    """The changes of a cluster, aligned again with _align so that no change is split in two;
    or an inversion inside the cluster with the changes either side of it, whichever costs
    less by _cost (e.g. [26_29inv;30C>G] rather than [25_26insCC;29_30del])."""
    r0, r1, a0, a1 = cluster[0][0], cluster[-1][1], cluster[0][2], cluster[-1][3]
    n, m = r1 - r0, a1 - a0
    if max(n, m) > MAX_CLUSTER_LENGTH:
        return cluster
    if len(cluster) > 1:  # the same number of edits, with each change in one piece
        cluster = _offset_blocks(ref[r0:r1], alt[a0:a1], r0, a0)
    if min(n, m) < MIN_INVERSION_LENGTH:
        return cluster
    best, best_cost = cluster, _cost(ref, alt, cluster)
    if best_cost <= (3, 2):  # an inversion costs at least that much (2 edits, 1 change): it cannot be better
        return cluster
    inverted, region = reverse_complement(ref[r0:r1]), alt[a0:a1]
    substrings = _maximal_common_substrings(inverted, region)
    # the longest common substrings (maximal: not extending further), and in small regions
    # also shorter ones, nearest first to the diagonals of the changes around them
    longest = heapq.nlargest(20, substrings)
    nearest: list[tuple[int, int, int]] = []
    if n * m <= 2500:

        def distance(length: int, p: int, q: int) -> int:
            diagonal = (q - length) - (n - p)  # alt start minus ref start, within the region
            return min(abs(diagonal), abs(diagonal - (m - n)))

        # every common substring ending at p, q (in the order of p, then q, then length)
        every = [
            (length, p - (size - k), q - (size - k))
            for size, p, q in substrings
            for k in range(1, size + 1)
            for length in range(MIN_INVERSION_LENGTH, k + 1)
        ]
        every.sort(key=lambda c: (c[1], c[2], c[0]))
        nearest = heapq.nsmallest(20, every, key=lambda c: (distance(*c), -c[0]))
    candidates = list(dict.fromkeys(longest + nearest))
    for length, p, q in candidates:
        r_inv, a_inv = r0 + n - p, a0 + q - length  # inverted[p - length:p] is ref[r_inv:r_inv + length]
        # residues at the ends that inverting leaves unchanged are not part of the inversion
        # (a stretch that is its own reverse complement is not changed by inverting it)
        while length >= 2 and ref[r_inv] == alt[a_inv] and ref[r_inv + length - 1] == alt[a_inv + length - 1]:
            r_inv, a_inv, length = r_inv + 1, a_inv + 1, length - 2
        if length < MIN_INVERSION_LENGTH:
            continue
        # Lower bounds of the cost, to skip candidates that cannot cost less than the best
        # (so the result is the same as aligning every candidate): the inversion (2 edits,
        # 1 change) and the bounds of both sides, then again with the left side aligned.
        left = (ref[r0:r_inv], alt[a0:a_inv], r0, a0)
        right = (ref[r_inv + length : r1], alt[a_inv + length : a1], r_inv + length, a_inv + length)
        bounds = [_side_bound(side[0], side[1]) for side in (left, right)]
        if (3 + sum(b[0] for b in bounds), 2 + sum(b[1] for b in bounds)) >= best_cost:
            continue
        left_blocks = _offset_blocks(*left)
        left_cost = _cost(ref, alt, left_blocks)
        if (3 + left_cost[0] + bounds[1][0], 2 + left_cost[1] + bounds[1][1]) >= best_cost:
            continue
        blocks = left_blocks + [[r_inv, r_inv + length, a_inv, a_inv + length]] + _offset_blocks(*right)
        cost = _cost(ref, alt, blocks)
        if cost < best_cost:
            best, best_cost = blocks, cost
    return best


def _refine(ref: str, alt: str, blocks: list[list[int]]) -> list[list[int]]:
    """the changes, with each cluster of nearby changes aligned again so that no change is
    split in two, and with an inversion where that needs fewer edits"""
    result: list[list[int]] = []
    k = 0
    while k < len(blocks):
        j = k
        while (
            j + 1 < len(blocks)
            and blocks[j + 1][0] - blocks[j][1] <= CLUSTER_GAP
            and blocks[j + 1][2] - blocks[j][3] <= CLUSTER_GAP
        ):
            j += 1
        result += _refine_cluster(ref, alt, blocks[k : j + 1])
        k = j + 1
    return result


def _shift_3prime(ref: str, alt: str, block: list[int], limit: int) -> None:
    """Move a pure deletion or insertion 3' while the result is the same; `limit` is the
    ref index it must stay at least one residue before (start of the next change)."""
    r_start, r_end, a_start, a_end = block
    if r_end > r_start and a_end == a_start:  # deletion
        while r_end < limit - 1 and ref[r_start] == ref[r_end]:
            r_start, r_end, a_start, a_end = r_start + 1, r_end + 1, a_start + 1, a_end + 1
    elif r_end == r_start and a_end > a_start:  # insertion
        while r_start < limit - 1 and alt[a_start] == ref[r_start]:
            r_start, r_end, a_start, a_end = r_start + 1, r_end + 1, a_start + 1, a_end + 1
    block[:] = [r_start, r_end, a_start, a_end]


def _normalize(ref: str, alt: str, blocks: list[list[int]]) -> list[list[int]]:
    """3'-shift each change, then give insertions at either end of ref a flanking residue
    (they cannot be described as an insertion between two residues): the block is widened
    to include the first / last residue and merged with any change it then touches.
    Insertions at the 3' end that are duplications are left alone."""
    limit = len(ref) + 1
    for block in reversed(blocks):
        _shift_3prime(ref, alt, block, limit)
        limit = block[0]
    for k, block in enumerate(blocks):
        if not block:  # already merged into its neighbour
            continue
        r_start, r_end, a_start, a_end = block
        if r_start != r_end:
            continue
        n = a_end - a_start
        if r_start == 0:
            block[:] = [0, 1, a_start, a_end + 1]
        elif r_start == len(ref) and not (r_start >= n and ref[r_start - n :] == alt[a_start:a_end]):
            block[:] = [r_start - 1, r_start, a_start - 1, a_end]
        else:
            continue
        # merge with the nearest remaining changes on either side while they touch or overlap
        merged = True
        while merged:
            merged = False
            before = next((j for j in range(k - 1, -1, -1) if blocks[j]), None)
            after = next((j for j in range(k + 1, len(blocks)) if blocks[j]), None)
            for other in (before, after):
                if other is not None and blocks[other][1] >= block[0] and blocks[other][0] <= block[1]:
                    first, second = sorted((block, blocks[other]))
                    block[:] = [first[0], max(first[1], second[1]), first[2], max(first[3], second[3])]
                    blocks[other] = []
                    merged = True
    return [block for block in blocks if block]


# --------------------------------------------------------------------------- nucleotides


class _Nucleotide:
    """describes changes between two nucleotide sequences"""

    def __init__(self, kind: str, ref: str, alt: str, offset: int, merge_one_nt: str, min_copy: int):
        self.kind, self.ref, self.alt = kind, ref, alt
        self.offset, self.merge_one_nt, self.min_copy = offset, merge_one_nt, min_copy

    def coord(self, index: int) -> int:
        """HGVS coordinate of 0-based ref index; c. and r. numbering has no position 0"""
        start = self.offset + 1
        pos = start + index
        if self.kind in "cr" and start <= 0 <= pos:
            pos += 1
        return pos

    def fmt(self, seq: str) -> str:
        """sequence as written in the description (RNA: lowercase with u)"""
        return seq.lower().replace("t", "u") if self.kind == "r" else seq

    def span(self, start: int, end: int) -> str:
        """coordinates of ref[start:end]"""
        if end - start == 1:
            return str(self.coord(start))
        return f"{self.coord(start)}_{self.coord(end - 1)}"

    def inserted(self, seq: str) -> str:
        """an inserted sequence, by reference to a copy in ref if long enough"""
        if len(seq) >= max(2, self.min_copy):  # a copy is a range of at least two
            idx = self.ref.rfind(seq)
            if idx >= 0:
                return self.span(idx, idx + len(seq))
            idx = self.ref.rfind(reverse_complement(seq))
            if idx >= 0:
                return self.span(idx, idx + len(seq)) + "inv"
        return self.fmt(seq)

    def mergeable(self, left: list[int], right: list[int]) -> bool:
        """two changes one nucleotide apart: one delins if they affect one amino acid"""
        if right[0] - left[1] != 1 or self.merge_one_nt == "never":
            return False
        if self.merge_one_nt == "always":
            return True
        if self.kind not in "cr":
            return False
        first, last = self.coord(left[0]), self.coord(max(right[1] - 1, right[0]))
        return first > 0 and last > 0 and (first - 1) // 3 == (last - 1) // 3

    def describe(self, block: list[int], prev_end: int = 0) -> str:
        """description of one change; prev_end is where the previous change ends in ref
        (a duplicated stretch must not overlap it)"""
        r_start, r_end, a_start, a_end = block
        ref, deleted, inserted = self.ref, self.ref[r_start:r_end], self.alt[a_start:a_end]
        if not deleted:  # insertion or duplication between r_start - 1 and r_start
            n = len(inserted)
            if r_start - n >= prev_end and ref[r_start - n : r_start] == inserted:
                return f"{self.span(r_start - n, r_start)}dup"
            return f"{self.coord(r_start - 1)}_{self.coord(r_start)}ins{self.inserted(inserted)}"
        if not inserted:
            return f"{self.span(r_start, r_end)}del"
        if len(deleted) == len(inserted) == 1:
            return f"{self.coord(r_start)}{self.fmt(deleted)}>{self.fmt(inserted)}"
        if len(deleted) == len(inserted) > 1 and inserted == reverse_complement(deleted):
            return f"{self.span(r_start, r_end)}inv"
        return f"{self.span(r_start, r_end)}delins{self.inserted(inserted)}"

    def variants(self) -> list[str]:
        """descriptions of all changes, 5' to 3'"""
        blocks: list[list[int]] = []
        for block in _refine(self.ref, self.alt, _blocks(self.ref, self.alt, inversions=True)):
            # an inversion stays separate, even next to another change (as in the spec's
            # g.[776788_93191545inv;93191546T>C])
            if (
                blocks
                and self.mergeable(blocks[-1], block)
                and not _is_inversion(self.ref, self.alt, blocks[-1])
                and not _is_inversion(self.ref, self.alt, block)
            ):
                blocks[-1][1], blocks[-1][3] = block[1], block[3]
            else:
                blocks.append(block)
        blocks = _normalize(self.ref, self.alt, blocks)
        return [self.describe(block, blocks[k - 1][1] if k else 0) for k, block in enumerate(blocks)]


# --------------------------------------------------------------------------- protein


class _Protein:  # pylint: disable=too-many-instance-attributes
    """describes the protein consequence of changes between two coding sequences"""

    def __init__(self, ref_dna: str, alt_dna: str, offset: int, fs_short: bool, min_copy: int):
        frame = (3 - offset) % 3
        self.ref_dna, self.alt_dna = ref_dna[frame:], alt_dna[frame:]
        self.aa_offset = (offset + 2) // 3
        # each translation once: the variant's whole translation, and its part up to the first stop
        self.ref_full, self.alt_full = translate(self.ref_dna, to_stop=False), translate(self.alt_dna, to_stop=False)
        self.ref, self.alt = _up_to_stop(self.ref_full), _up_to_stop(self.alt_full)
        self.frameshift = (len(alt_dna) - len(ref_dna)) % 3 != 0
        self.fs_short, self.min_copy = fs_short, min_copy

    def res(self, index: int) -> str:
        """residue at 0-based index of the reference protein, e.g. 'Gly3'"""
        return f"{AA3[self.ref[index]]}{index + self.aa_offset + 1}"

    def span(self, start: int, end: int) -> str:
        """residues ref[start:end], e.g. 'Gly4' or 'Gly4_Ser6'"""
        return self.res(start) if end - start == 1 else f"{self.res(start)}_{self.res(end - 1)}"

    @staticmethod
    def aa(seq: str) -> str:
        """one-letter to three-letter amino acid codes"""
        return "".join(AA3[x] for x in seq)

    def inserted(self, seq: str) -> str:
        """inserted residues, by reference to a copy in ref if long enough"""
        if len(seq) >= max(2, self.min_copy) and "*" not in seq:  # a copy is a range of at least two
            idx = self.ref.rfind(seq)
            if idx >= 0:
                return self.span(idx, idx + len(seq))
        return self.aa(seq)

    def synonymous(self) -> list[str]:
        """changed codons when the protein is unchanged, e.g. ['Cys188=']"""
        changed = [
            i
            for i in range(len(self.ref))
            if self.ref_dna[3 * i : 3 * i + 3] != self.alt_dna[3 * i : 3 * i + 3] and len(self.alt_dna) >= 3 * i + 3
        ]
        runs: list[list[int]] = []
        for i in changed:
            if runs and runs[-1][1] == i:
                runs[-1][1] = i + 1
            else:
                runs.append([i, i + 1])
        return [f"{self.span(start, end)}=" for start, end in runs]

    def extension(self, i: int) -> str:
        """the reference stop codon at index i is changed"""
        new_stop = self.alt.find("*", i + 1)
        tail = f"Ter{new_stop - i}" if new_stop >= 0 else "Ter?"
        return f"{self.res(i)}{AA3[self.alt[i]]}ext{tail}"

    def describe(self, block: list[int], alt: str, prev_end: int = 0) -> tuple[str, bool]:
        """description of one in-frame change to alt, and whether translation stops there"""
        r_start, r_end, a_start, a_end = block
        ref, deleted, inserted = self.ref, self.ref[r_start:r_end], alt[a_start:a_end]
        if deleted == "*" and r_start == len(ref) - 1 and inserted:  # stop codon changed: extension
            tail = f"Ter{inserted.index('*')}" if "*" in inserted else "Ter?"
            return f"{self.res(r_start)}{AA3[inserted[0]]}ext{tail}", True
        stops = "*" in inserted
        if stops:  # amino acids after a new stop are not listed
            inserted = inserted[: inserted.index("*") + 1]
            if inserted == "*" and deleted:  # nonsense
                return f"{self.res(r_start)}Ter", True
        if not deleted:
            n = len(inserted)
            if r_start - n >= prev_end and ref[r_start - n : r_start] == inserted:
                return f"{self.span(r_start - n, r_start)}dup", stops
            return f"{self.res(r_start - 1)}_{self.res(r_start)}ins{self.inserted(inserted)}", stops
        if not inserted:
            return f"{self.span(r_start, r_end)}del", stops
        if len(deleted) == len(inserted) == 1:
            return f"{self.res(r_start)}{AA3[inserted]}", stops
        return f"{self.span(r_start, r_end)}delins{self.inserted(inserted)}", stops

    def variants(self) -> list[str]:
        """descriptions of the protein changes, N- to C-terminal"""
        ref, alt = self.ref, self.alt
        if not ref:  # no complete codon in the reference: nothing to compare with
            return [] if self.ref_dna == self.alt_dna else ["?"]
        if ref == alt:
            return self.synonymous()
        i = 0
        while i < min(len(ref), len(alt)) and ref[i] == alt[i]:
            i += 1
        # The change lies beyond the end of one of the given sequences (a translation ran
        # off its end without a stop codon): the effect on the protein is unknown, "p.?".
        if i >= len(alt) or (i >= len(ref) and self.frameshift):
            return ["?"]
        if i == 0 and self.aa_offset == 0 and ref[0] == "M":
            return ["Met1?"]

        # Is the reference stop codon kept (at its position moved by an in-frame change)?
        # Only a change of the stop codon itself is an extension; residues added before an
        # unchanged stop codon are an insertion or duplication.
        through = self.alt_full
        stop_index = -1
        if ref.endswith("*") and not self.frameshift:
            stop_index = len(ref) - 1 + (len(self.alt_dna) - len(self.ref_dna)) // 3
        stop_kept = 0 <= stop_index < len(through) and through[stop_index] == "*"
        if i < len(ref) and ref[i] == "*" and not stop_kept:
            return [self.extension(i)]
        if alt[i] == "*":  # nonsense: the first changed residue is a stop
            # (a stop after the end of the reference translation: effect unknown)
            return [f"{self.res(i)}Ter"] if i < len(ref) else ["?"]
        if self.frameshift:
            if self.fs_short:
                return [f"{self.res(i)}fs"]
            new_stop = alt.find("*", i)
            tail = f"Ter{new_stop - i + 1}" if new_stop >= 0 else "Ter?"
            return [f"{self.res(i)}{AA3[alt[i]]}fs{tail}"]

        # In frame: compare with the variant translated through any new stop codon, up to
        # the reference stop codon, so the alignment follows the DNA change (an inserted stop
        # is an insertion, a replaced codon a substitution).  Residues after a new stop are
        # dropped when describing.
        if stop_kept:
            # Two readings of the variant protein: through any new stop up to the moved
            # reference stop (so an inserted stop is an insertion), or up to its first stop
            # (residues and stops inserted after the stop codon are not translated).
            readings = [through[: stop_index + 1], alt]
        elif ref.endswith("*") and alt.endswith("*") and len(alt) - 1 < stop_index:
            ref, readings = ref[:-1], [alt]  # stop codon lost, but a new stop comes first
        else:
            readings = [alt]  # stop codon lost (an extension) or no stop codon in ref
        # the reading with the shortest description; on a tie, the first
        return min((self.describe_reading(ref, reading) for reading in readings), key=lambda d: d[0])[1]

    def describe_reading(self, ref: str, reading: str) -> tuple[int, list[str]]:
        """descriptions of the in-frame changes from ref to reading, and how many residues
        they list (residues after a new stop are not listed)"""
        blocks = _normalize(ref, reading, _blocks(ref, reading, inversions=False))
        stop_removed = ref.endswith("*") and any(
            b[0] <= len(ref) - 1 < b[1] and b[3] - b[2] < b[1] - b[0] for b in blocks
        )
        if stop_removed and "*" not in reading:  # and the given sequence ends: effect unknown
            return 0, ["?"]
        result, listed = [], 0
        for k, block in enumerate(blocks):
            description, stops = self.describe(block, reading, blocks[k - 1][1] if k else 0)
            result.append(description)
            inserted = reading[block[2] : block[3]]
            listed += block[1] - block[0] + len(inserted[: inserted.index("*") + 1] if "*" in inserted else inserted)
            if stops:
                break
        return listed, result


# --------------------------------------------------------------------------- API


_NOT_BASES = str.maketrans("", "", "ACGTN")  # deletes A, C, G, T and N


def _clean(seq: str, what: str) -> str:
    seq = seq.strip().upper().replace("U", "T")
    if not seq or seq.translate(_NOT_BASES):  # anything left is not a base
        raise ValueError(f"Invalid {what} sequence")
    return seq


# Protein descriptions are computed from a window of codons around the change (see
# _protein_window): this many codons of context are kept on each side of the changed region.
PROTEIN_CONTEXT_CODONS = 40
# The window's result is used only when every residue it names is at least this far inside the
# window, and every insertion is shorter than it (so a shift, a duplication or a copy cannot
# reach the window's edge).
PROTEIN_MARGIN_RESIDUES = 16
# the codons before the first stop codon of a sequence, matched in C
_BEFORE_STOP = re.compile(r"(?:(?!TAA|TAG|TGA)[ACGTN]{3})*")
_RESIDUE_NUMBER = re.compile(r"\d+")


def _stop_in_frame(dna: str, end: int) -> bool:
    """whether an in-frame stop codon lies within dna[:end] (dna starts at a codon boundary and
    contains only bases; end is a multiple of 3)"""
    before_stop = _BEFORE_STOP.match(dna, 0, end)
    assert before_stop is not None  # the pattern matches the empty string
    return before_stop.end() + 3 <= end


def _protein_window(ref: str, alt: str, offset: int, fs_short: bool, min_copy: int) -> Optional[list[str]]:
    """The protein descriptions, computed from a window of codons around the changed region, or
    None when the window might not give the same answer as the whole coding sequences.

    The codons before the first difference are identical, so the protein is identical before it,
    and an in-frame stop codon there ends both translations alike: no change ("p.="). Otherwise
    the window is the changed codons with PROTEIN_CONTEXT_CODONS on each side; it is used when
    the change keeps the frame, the window holds no stop codon and does not reach the end of a
    sequence, and the descriptions keep PROTEIN_MARGIN_RESIDUES from the window's edges and have
    no insertion longer than the margin. Otherwise None, and the whole translation is used."""
    frame = (3 - offset) % 3
    ref_s, alt_s = ref[frame:], alt[frame:]
    shift = len(alt_s) - len(ref_s)
    if shift % 3 or len(ref_s) < 3:
        return None
    limit = min(len(ref_s), len(alt_s))
    prefix = _common_length(ref_s, alt_s, limit, from_end=False)
    suffix = _common_length(ref_s, alt_s, limit - prefix, from_end=True)
    start = max(0, prefix // 3 - PROTEIN_CONTEXT_CODONS)
    if start and _stop_in_frame(ref_s, 3 * start):
        return []  # both translations end at the same stop, before the change
    last_end = len(ref_s) - suffix  # the reference bases after this are identical to the variant's
    end = min(len(ref_s) // 3, -(-last_end // 3) + PROTEIN_CONTEXT_CODONS)
    if end <= start or end >= len(ref_s) // 3 or end + shift // 3 >= len(alt_s) // 3:
        return None  # the window reaches the end of a sequence
    ref_w, alt_w = ref_s[3 * start : 3 * end], alt_s[3 * start : 3 * end + shift]
    if _stop_in_frame(ref_w, len(ref_w)) or _stop_in_frame(alt_w, len(alt_w)):
        return None
    aa_offset = (offset + 2) // 3 + start  # residue number of the window's first codon, less one
    window = _Protein(ref_w, alt_w, 3 * aa_offset, fs_short, min_copy)
    descriptions = window.variants()
    low = 0 if start == 0 else PROTEIN_MARGIN_RESIDUES
    high = len(ref_w) // 3 - PROTEIN_MARGIN_RESIDUES
    for description in descriptions:
        if "?" in description or "Met1" in description or "ins" in description and not _short_insertion(description):
            return None
        for number in _RESIDUE_NUMBER.findall(description):
            residue = int(number) - 1 - aa_offset  # 0-based index in the window
            if residue < low or residue > high:
                return None
    return descriptions


def _short_insertion(description: str) -> bool:
    """whether an insertion in a description is shorter than the window margin"""
    m = re.search(r"ins((?:[A-Z][a-z]{2})+)", description)
    return m is not None and len(m.group(1)) // 3 < PROTEIN_MARGIN_RESIDUES


def extract_variants(
    prefix: str,
    ref_seq: str,
    var_seq: str,
    offset: int = 0,
    minus_strand: bool = False,
    *,
    fs_short: bool = False,
    merge_one_nt: str = "codon",
    min_copy_length: Optional[int] = None,
) -> list[str]:
    """HGVS descriptions (without prefix) of the changes from ref_seq to var_seq.

    prefix:          coordinate type, the last two characters are used ("g.", "c.", "r.", "p.", ...)
    ref_seq/var_seq: DNA or RNA sequences (any case, U or T)
    offset:          coordinate of the first base of ref_seq, minus 1 (c./r. skip position 0,
                     other coordinates start at 1, so offset must not be negative);
                     for "p." the coding DNA starts at the first codon boundary after it
    minus_strand:    reverse-complement both sequences first
    fs_short:        describe frameshifts in the short form (p.Glu5fs)
    merge_one_nt:    two changes one nucleotide apart become one delins when they affect one
                     amino acid ("codon", current HGVS rule), "always" (proposed rule), "never"
    min_copy_length: shortest inserted sequence described as a copy (default 10 nt / 3 aa;
                     never fewer than 2)
    """
    if merge_one_nt not in ("codon", "always", "never"):
        raise ValueError("merge_one_nt must be 'codon', 'always' or 'never'")
    ref, alt = _clean(ref_seq, "reference"), _clean(var_seq, "variant")
    if minus_strand:
        ref, alt = reverse_complement(ref), reverse_complement(alt)
    kind = prefix[-2:-1] if prefix.endswith(".") else ""
    if offset < 0 and kind not in ("c", "r"):
        raise ValueError(f"Negative offset: {prefix!r} coordinates start at 1")
    if kind == "p":
        min_copy = min_copy_length or MIN_COPY_LENGTH_AA
        windowed = _protein_window(ref, alt, offset, fs_short, min_copy)
        if windowed is not None:
            return windowed
        return _Protein(ref, alt, offset, fs_short, min_copy).variants()
    if kind not in ("g", "c", "r", "n", "m", "o"):
        raise ValueError(f"Unsupported prefix {prefix!r}")
    if ref == alt:  # no change
        return []
    return _Nucleotide(kind, ref, alt, offset, merge_one_nt, min_copy_length or MIN_COPY_LENGTH_NT).variants()


def extract_variant_string(
    prefix: str,
    ref_seq: str,
    var_seq: str,
    max_mutations: Optional[int] = None,
    offset: int = 0,
    minus_strand: bool = False,
    **options,
) -> str:
    """HGVS description of the change from ref_seq to var_seq, e.g. 'c.20_23dup'.

    Several separate changes are returned as an allele, e.g. 'g.[2A>T;6C>G]', no change as
    'g.='.  For "p." a change whose effect lies beyond the end of the given sequence gives
    'p.?' (effect unknown).  Keyword options are passed to extract_variants.

    >>> extract_variant_string("c.", "CATGACA", "CATATAACA", offset=2073)
    'c.2077delinsATA'
    >>> extract_variant_string("g.", "CATCAGCCT", "CACTGACCT", offset=32361327)
    'g.32361330_32361333inv'
    >>> extract_variant_string("g.", "ATCGATCGATCGATCGAGGGTCCC", "ATCGATCGATCGATCGAATCGATCGATCGGGGTCCC")
    'g.17_18ins5_16'
    >>> extract_variant_string("c.", "CAGGGT", "CATGGT", offset=-26)
    'c.-23G>T'
    >>> extract_variant_string("p.", "ATGGTTGGTTCA", "ATGGTTTAGACA")
    'p.Gly3Ter'
    >>> extract_variant_string("p.", "TGC", "TGT", offset=561)
    'p.Cys188='
    >>> extract_variant_string("g.", "GATTACA", "GATTACA")
    'g.='
    """
    variants = extract_variants(prefix, ref_seq, var_seq, offset, minus_strand, **options)
    if not variants:
        return prefix + "="
    if max_mutations is not None and len(variants) > max_mutations:
        raise TooManyVariationsException(f"Too many variations ({len(variants)}) in {var_seq}")
    if len(variants) == 1:
        return prefix + variants[0]
    return prefix + "[" + ";".join(variants) + "]"
