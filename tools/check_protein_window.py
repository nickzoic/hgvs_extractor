#!/usr/bin/env python3
"""Check that the protein window gives the whole translation's description wherever it applies.

Random long coding sequences with 1-3 in-frame changes (and sometimes a frameshift), with stop codons
placed near the window's expected edges, and random frame offsets. Each case where the window gives a
description is compared with the description from the whole translation.

    PYTHONPATH=src python tools/check_protein_window.py SEED CASES
"""

# pylint: disable=protected-access

import collections
import random
import sys

from hgvs_extractor import extractor

CODONS = ["GCT", "GCC", "AAA", "GAT", "CTG", "TTA", "GGT", "CCA"]
STOPS = ["TAA", "TAG", "TGA"]


def case(rng: random.Random) -> tuple[str, str, int]:
    """a coding sequence with stops near the window edges, a changed copy, and a frame offset"""
    body = [rng.choice(CODONS) for _ in range(rng.choice([120, 200, 400]))]
    for _ in range(rng.randint(0, 3)):
        j = rng.choice([rng.randrange(len(body)), 40 + rng.randint(-3, 3), len(body) - 40 + rng.randint(-3, 3)])
        if 0 <= j < len(body):
            body[j] = rng.choice(STOPS)
    ref = "ATG" + "".join(body) + rng.choice(["TAA", "TAG", "TGA", "GGG"])
    alt = list(ref)
    for _ in range(rng.randint(1, 3)):
        i = rng.randrange(3, max(4, len(alt) - 3))
        i -= i % 3
        op = rng.random()
        if op < 0.4:
            alt[i : i + 3] = list(rng.choice(CODONS + STOPS))
        elif op < 0.6:
            del alt[i : i + 3 * rng.randint(1, 2)]
        elif op < 0.8:
            alt[i:i] = list(rng.choice(CODONS))
        else:
            alt[i:i] = alt[i : i + 3]
    if rng.random() < 0.1:  # a frameshift now and then
        middle = len(alt) // 2
        del alt[middle]
    return ref, "".join(alt) or "ATG", rng.choice([0, 0, 1, 2])


def main() -> None:
    rng = random.Random(int(sys.argv[1]))
    counts: collections.Counter = collections.Counter()
    for _ in range(int(sys.argv[2])):
        ref, alt, offset = case(rng)
        window = extractor._protein_window(ref, alt, offset, False, extractor.MIN_COPY_LENGTH_AA)
        if window is None:
            counts["fallback"] += 1
            continue
        whole = extractor._Protein(ref, alt, offset, False, extractor.MIN_COPY_LENGTH_AA).variants()
        counts["window agrees" if window == whole else "window DIFFERS"] += 1
        if window != whole:
            print("differs:", offset, window, whole)
    print(dict(counts))


if __name__ == "__main__":
    main()
