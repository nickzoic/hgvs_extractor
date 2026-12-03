#!/usr/bin/env python3
"""Time extraction against the length of the identical flanks around a change.

A reference of 2 * FLANK bases (or codons) and a variant with two changes in the middle, so that the
prefix and suffix equal the reference. Nucleotide (g., c.) and protein (p.) descriptions are timed.

    PYTHONPATH=src:tools python tools/flank_timing.py [src-directory]

Pass another source directory to compare two versions of the package (e.g. a git checkout made with
`git archive <commit> src | tar -x`).
"""

import random
import sys
import time

if len(sys.argv) > 1:
    sys.path.insert(0, sys.argv[1])
from hgvs_extractor import extract_variant_string  # noqa: E402  (after the path is set)

CODONS = ["GCT", "GCC", "GCA", "GCG", "AAA", "AAG", "GAT", "GAC", "CTG", "TTA", "TTG", "GGT", "GGC", "CCT"]


def coding_case(rng: random.Random, codons: int) -> tuple[str, str]:
    """an open reading frame, and a copy with two codon substitutions in its middle"""
    ref_body = [rng.choice(CODONS) for _ in range(codons)]
    ref = "ATG" + "".join(ref_body) + "TAA"
    alt_body = list(ref_body)
    for _ in range(2):
        i = len(alt_body) // 2 + rng.randint(-20, 20)
        alt_body[i] = rng.choice(CODONS)
    return ref, "ATG" + "".join(alt_body) + "TAA"


def nucleotide_case(rng: random.Random, bases: int) -> tuple[str, str]:
    """a random sequence, and a copy with two substitutions in its middle"""
    ref = "".join(rng.choices("ACGT", k=bases))
    alt = list(ref)
    for _ in range(2):
        i = len(alt) // 2 + rng.randint(-20, 20)
        alt[i] = rng.choice([b for b in "ACGT" if b != alt[i]])
    return ref, "".join(alt)


def time_per_case(prefix: str, cases: list[tuple[str, str]]) -> float:
    """microseconds per extraction (the best of three runs)"""
    best = float("inf")
    for _ in range(3):
        started = time.perf_counter()
        for ref, alt in cases:
            extract_variant_string(prefix, ref, alt)
        best = min(best, time.perf_counter() - started)
    return best / len(cases) * 1e6


def main() -> None:
    rng = random.Random(21)
    print(f"{'flank':>8}  {'g.':>10}  {'c.':>10}  {'p.':>10}   (µs per extraction)")
    for flank in (300, 3000, 10000, 30000):
        nucleotide = [nucleotide_case(rng, flank) for _ in range(max(3, 30000 // flank))]
        coding = [coding_case(rng, flank // 3) for _ in range(max(3, 30000 // flank))]
        g = time_per_case("g.", nucleotide)
        c = time_per_case("c.", coding)
        p = time_per_case("p.", coding)
        print(f"{flank:>8}  {g:>10,.0f}  {c:>10,.0f}  {p:>10,.0f}")


if __name__ == "__main__":
    main()
