"""Time g. and p. extraction of the 300 bp read datasets of benchmark.py (best of 5 runs).

Run from the repository root: python tools/read_timing.py fast|pure  (pure turns off rapidfuzz and fastprefix)
"""

# pylint: disable=protected-access,wrong-import-position,import-error
import sys
import time

sys.path[:0] = ["src", "tests", "tools"]
import benchmark
import hgvs_extractor.extractor as m
from hgvs_extractor import extract_variant_string as ev

saved = (m._edit_distance, m._opcodes, m._shared_prefix, m._shared_suffix)
mode = sys.argv[1]
if mode == "pure":
    m._edit_distance = m._opcodes = m._shared_prefix = m._shared_suffix = None  # type: ignore[assignment]
for n, ch in ((1, 1), (3, 3)):
    reads = benchmark._reads(300, ch, 1000, 2 if ch == 1 else 3)
    row = []
    for prefix in ("g.", "p."):
        best = 1e9
        for _ in range(5):
            t = time.perf_counter()
            for r in reads:
                ev(prefix, r["ref"], r["alt"])
            best = min(best, (time.perf_counter() - t) / len(reads) * 1e6)
        row.append(best)
    print(f"{mode} {ch}: g. {row[0]:.0f} us  p. {row[1]:.0f} us")
