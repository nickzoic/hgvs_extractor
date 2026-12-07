# Benchmark: variant extraction tools

Tools that extract an HGVS variant description from a reference and an observed sequence,
compared on the same inputs and checked the same way. (VariantValidator and the biocommons
`hgvs` package validate, map and normalize existing descriptions; they do not extract one from
two sequences, so they are not included.)

| tool | version | method | language |
|---|---|---|---|
| hgvs_extractor | 0.1.0 | fewest-edits banded alignment (rapidfuzz for regions up to 3000 bases and fastprefix for common prefixes, when installed), clusters realigned with an affine gap cost, inversion search | Python (optional rapidfuzz, fastprefix) |
| [countess-variant-caller](https://github.com/CountESS-Project/countess-variant-caller) | 0.1.1 | rapidfuzz Levenshtein opcodes | Python, rapidfuzz (C++) |
| Mutalyzer 2 [description-extractor](https://github.com/mutalyzer/description-extractor) | git 155b79d | shortest description by weights (Vis et al., Bioinformatics 2015) | C++ with a Python wrapper |
| Mutalyzer 3 `mutalyzer.description_extractor` | mutalyzer 3.1.1 | description-extractor 3.0.0 and Mutalyzer 3's description model | C++ and Python |
| [mutalyzer-algebra](https://github.com/mutalyzer/algebra) `extract_sequence` | 1.5.2 | graph of all minimal alignments (Santcroos et al., 2025) | Python |
| [VarSim](https://github.com/liu-sun/VarSim) `extract_with_positions` | 2.0.1 (commit 045fff3) | diff of the first and last differing bases (one delins for all changes between them) | Python (Biopython) |

## Method

Datasets (`tools/benchmark.py`, all deterministic):

* **HGVS specification examples**: the 27 DNA and RNA examples of HGVS Nomenclature 21.1.5 that
  show both sequences (from `tests/test_hgvs_spec_examples.py`), as DNA and numbered from 1.
* **description-extractor test cases**: its 18 test cases; "as expected" is its own results.
* **random short pairs**: 5000 references of 5 to 60 bases (every third AT-rich) with 1 to 4
  random substitutions, deletions, insertions, duplications or inversions.
* **300 bp, 1 change** and **300 bp, 3 changes**: 1000 reads each of one random 300 bp
  reference with substitutions or 1-3 base deletions or insertions, far apart.
* **10 kb, 5 changes**: 20 sequences of a random 10 kb reference with 5 such changes.

Every description is applied to the reference by one checker (`apply_description`, which
understands all the tools' notations: repeats such as `insATCG[3]`, inserted copies such as
`ins5_16inv`, composite insertions such as `ins[2_13;GGTC]`):

* **correct**: it gives the observed sequence;
* **valid**: its positions are inside the reference (no position 0, none after the last), and
  its changes are in order and do not overlap;
* **as expected**: it is the description given by the specification (or by
  description-extractor, for its test cases).

All tools are called with `g.` coordinates. Time is the mean per call over one run, in one
Linux x86_64 environment with CPython 3.12 (Mutalyzer 2 was built for CPython 3.11, the oldest
available here). "Pure Python" turns off both rapidfuzz and fastprefix.

To reproduce, install each tool (see the docstring of `tools/benchmark.py`), then:

```sh
PYTHONPATH=src:tests:tools python tools/benchmark.py run "hgvs_extractor" --out results/ve.json
PYTHONPATH=src:tests:tools python tools/benchmark.py report results/*.json
```

## Summary

* **Correctness.** hgvs_extractor gave a correct, valid description in every one of the 7065
  cases, with rapidfuzz and in pure Python. Mutalyzer 3 and mutalyzer-algebra were always correct,
  but 3.3% and 4.3% of their descriptions of the random pairs use positions outside the reference:
  an insertion before the first base (`0_1insC`) or after the last (`7_8insG` for a 7-base
  reference), where HGVS has no flanking position (hgvs_extractor writes a delins of the first or
  last base). Mutalyzer 2 also gave 41 wrong descriptions (0.8%; fixed in the description-extractor 3
  used by Mutalyzer 3). countess-variant-caller gave 147 wrong descriptions of the random pairs
  (2.9%), and 11 of the 1000 reads with three changes, e.g. `[128_129insT;128_129dup;...]` for
  `128_129insTGA`.
* **The HGVS specification.** hgvs_extractor gave the specification's description for 24 of the 27
  examples, in both modes; the other three are numbered for `c.` or `r.` coordinates (`-49G>T`
  is `3G>T` as `g.`, and `r.775_777delinsc` is two deletions), where here all tools get `g.`. Mutalyzer 2 and 3 gave 19,
  mutalyzer-algebra 14 (it prefers repeat notation, e.g. `2_7AT[4]` for `6_7dup`) and
  countess-variant-caller 13.
* **Description size.** Mutalyzer 2 and 3 use the fewest changes (1.70 per random pair, against
  1.99): they minimize the length of the description, joining changes separated by unchanged
  bases into one delins, which HGVS describes separately (see "Comparison with Mutalyzer's
  description-extractor" in the README).
* **Speed.** countess-variant-caller is the fastest of the tools that align (5-12 µs per read), with
  its alignment in compiled code. hgvs_extractor takes 10 µs for a 300 bp read with one change
  (Mutalyzer 2: 13 µs), 33 µs with three (rapidfuzz and fastprefix; pure Python 129 µs;
  Mutalyzer 2: 47 µs, Mutalyzer 3: 250 µs, mutalyzer-algebra: 303 µs), and 0.61 ms for 10 kb with
  five changes (pure Python 0.56 ms; Mutalyzer 2: 0.52 ms, Mutalyzer 3: 0.91 ms, countess-variant-caller:
  1.9 ms, mutalyzer-algebra: 17 ms). Mutalyzer 2's C++ is faster than hgvs_extractor on the random short pairs
  (25 against 100 µs, 147 pure Python) and slightly faster on 10 kb. Single-run timings vary by about
  15% between runs, so the two hgvs_extractor modes are level on 10 kb.
* **Two modes.** With rapidfuzz installed, changed regions of up to 3000 bases are aligned by
  rapidfuzz; without it, by the banded aligner. The two give the same number of edits, and they
  differ in 3 of the 5000 random short pairs (both correct and valid); none of the other datasets
  differ.
* **VarSim** (2.0.1, built from its repository). Its extraction is correct, in that its descriptions
  give the observed sequence in every case, but it is much less specific. It writes all the changes
  between the first and last differing bases as one delin, so the three-change reads come out at 159
  characters against 25 for us. It never writes `dup` or `inv` (duplications become insertions,
  inversions become delins), and in 1.4% of the random pairs it writes insertions at positions outside
  the reference. Its exact agreement with us is 963 of 1000 single-change reads; the rest are
  duplications written as insertions. It is fast (2-8 µs), because it does no alignment. VarSim's own
  benchmark data is not in the released repository, so the comparison uses the fixture described in
  "VarSim comparison" below.

## Long flanks

`tools/flank_timing.py` times extraction when the identical flanks around two changes are long: a
reference of 300 to 30,000 bases (codons for `c.` and `p.`), with two changes in its middle.
Microseconds per extraction, best of three runs:

| flank | `g.` before | `g.` now | `c.` before | `c.` now | `p.` before | `p.` now |
|---|---|---|---|---|---|---|
| 300 | 28 | 31 | 54 | 56 | 59 | 59 |
| 3,000 | 42 | 45 | 48 | 55 | 391 | 71 |
| 10,000 | 33 | 36 | 71 | 74 | 1,185 | 107 |
| 30,000 | 97 | 96 | 107 | 104 | 3,508 | 225 |

"Before" is the code before the protein window (commit `27088be`). The nucleotide path is unchanged in
its work: its cost is linear in length at about 3 ns per base, from passes over the string in C.
For protein, the whole translation was about 80% of the time; now only the changed codons and their
context are translated, after a check in C for a stop codon in the identical prefix. Outputs are
identical before and after (checked on 6,300 nucleotide and protein pairs in both modes, and on the
benchmark datasets).

## Results

| tool | version | Python |
|---|---|---|
| Mutalyzer 3 description_extractor | mutalyzer 3.1.1, description-extractor 3.0.0 | 3.12.3 |
| VarSim extract_with_positions | 2.0.1 | 3.12.3 |
| countess-variant-caller | 0.1.3 | 3.12.3 |
| hgvs_extractor | 0.1.0 | 3.12.3 |
| hgvs_extractor (pure Python) | 0.1.0 | 3.12.3 |
| mutalyzer-algebra | 1.5.2 | 3.12.3 |
| Mutalyzer 2 description-extractor | git 155b79d | 3.11.18 |

### HGVS specification examples (27 cases)

| tool | correct and valid HGVS | correct, invalid positions | wrong or error | as expected | changes per case | characters per case | time per case |
|---|---|---|---|---|---|---|---|
| Mutalyzer 3 description_extractor | 27 | 0 | 0 | 19 | 1.15 | 7.3 | 66 µs |
| VarSim extract_with_positions | 27 | 0 | 0 | 16 | 1.00 | 9.1 | 2 µs |
| countess-variant-caller | 27 | 0 | 0 | 13 | 1.56 | 9.4 | 7 µs |
| hgvs_extractor | 27 | 0 | 0 | 24 | 1.04 | 7.2 | 21 µs |
| hgvs_extractor (pure Python) | 27 | 0 | 0 | 24 | 1.04 | 7.2 | 18 µs |
| mutalyzer-algebra | 27 | 0 | 0 | 14 | 1.15 | 8.4 | 124 µs |
| Mutalyzer 2 description-extractor | 27 | 0 | 0 | 19 | 1.15 | 7.3 | 162 µs |

### description-extractor test cases (18 cases)

| tool | correct and valid HGVS | correct, invalid positions | wrong or error | as expected | changes per case | characters per case | time per case |
|---|---|---|---|---|---|---|---|
| Mutalyzer 3 description_extractor | 18 | 0 | 0 | 17 | 1.39 | 9.8 | 71 µs |
| VarSim extract_with_positions | 18 | 0 | 0 | 9 | 0.94 | 12.1 | 3 µs |
| countess-variant-caller | 18 | 0 | 0 | 12 | 1.61 | 12.4 | 10 µs |
| hgvs_extractor | 18 | 0 | 0 | 18 | 1.39 | 9.9 | 36 µs |
| hgvs_extractor (pure Python) | 18 | 0 | 0 | 18 | 1.39 | 9.9 | 53 µs |
| mutalyzer-algebra | 18 | 0 | 0 | 11 | 1.44 | 11.2 | 61 µs |
| Mutalyzer 2 description-extractor | 18 | 0 | 0 | 18 | 1.39 | 9.9 | 34 µs |

### random short pairs (5000 cases)

| tool | correct and valid HGVS | correct, invalid positions | wrong or error | changes per case | characters per case | time per case |
|---|---|---|---|---|---|---|
| Mutalyzer 3 description_extractor | 4836 | 164 | 0 | 1.70 | 16.5 | 130 µs |
| VarSim extract_with_positions | 4928 | 72 | 0 | 0.97 | 21.3 | 2 µs |
| countess-variant-caller | 4636 | 217 | 147 | 2.58 | 21.5 | 6 µs |
| hgvs_extractor | 5000 | 0 | 0 | 1.99 | 18.0 | 100 µs |
| hgvs_extractor (pure Python) | 5000 | 0 | 0 | 1.99 | 18.0 | 147 µs |
| mutalyzer-algebra | 4787 | 213 | 0 | 1.88 | 18.4 | 104 µs |
| Mutalyzer 2 description-extractor | 4796 | 163 | 41 | 1.70 | 16.5 | 25 µs |

Invalid positions and exceptions: Mutalyzer 3 description_extractor: 66 position 0, 98 position after the end; VarSim extract_with_positions: 18 position 0, 54 position after the end; countess-variant-caller: 15 overlapping changes, 105 position 0, 97 position after the end; mutalyzer-algebra: 85 position 0, 128 position after the end; Mutalyzer 2 description-extractor: 64 position 0, 99 position after the end.

### 300 bp, 1 change (1000 cases)

| tool | correct and valid HGVS | correct, invalid positions | wrong or error | changes per case | characters per case | time per case |
|---|---|---|---|---|---|---|
| Mutalyzer 3 description_extractor | 1000 | 0 | 0 | 1.00 | 7.2 | 78 µs |
| VarSim extract_with_positions | 1000 | 0 | 0 | 1.00 | 7.4 | 15 µs |
| countess-variant-caller | 1000 | 0 | 0 | 1.00 | 7.2 | 5 µs |
| hgvs_extractor | 1000 | 0 | 0 | 1.00 | 7.2 | 10 µs |
| hgvs_extractor (pure Python) | 1000 | 0 | 0 | 1.00 | 7.2 | 10 µs |
| mutalyzer-algebra | 1000 | 0 | 0 | 1.00 | 7.3 | 54 µs |
| Mutalyzer 2 description-extractor | 1000 | 0 | 0 | 1.00 | 7.2 | 13 µs |

### 300 bp, 3 changes (1000 cases)

| tool | correct and valid HGVS | correct, invalid positions | wrong or error | changes per case | characters per case | time per case |
|---|---|---|---|---|---|---|
| Mutalyzer 3 description_extractor | 1000 | 0 | 0 | 2.96 | 24.9 | 250 µs |
| VarSim extract_with_positions | 1000 | 0 | 0 | 1.00 | 158.7 | 8 µs |
| countess-variant-caller | 989 | 0 | 11 | 3.12 | 25.9 | 12 µs |
| hgvs_extractor | 1000 | 0 | 0 | 2.98 | 25.0 | 33 µs |
| hgvs_extractor (pure Python) | 1000 | 0 | 0 | 2.98 | 25.0 | 129 µs |
| mutalyzer-algebra | 1000 | 0 | 0 | 2.96 | 25.7 | 303 µs |
| Mutalyzer 2 description-extractor | 1000 | 0 | 0 | 2.96 | 24.9 | 47 µs |

### 10 kb, 5 changes (20 cases)

| tool | correct and valid HGVS | correct, invalid positions | wrong or error | changes per case | characters per case | time per case |
|---|---|---|---|---|---|---|
| Mutalyzer 3 description_extractor | 20 | 0 | 0 | 5.00 | 48.4 | 909 µs |
| VarSim extract_with_positions | 20 | 0 | 0 | 1.00 | 6753.8 | 176 µs |
| countess-variant-caller | 20 | 0 | 0 | 5.20 | 50.9 | 1,903 µs |
| hgvs_extractor | 20 | 0 | 0 | 5.00 | 48.6 | 605 µs |
| hgvs_extractor (pure Python) | 20 | 0 | 0 | 5.00 | 48.6 | 558 µs |
| mutalyzer-algebra | 20 | 0 | 0 | 5.00 | 50.0 | 17 ms |
| Mutalyzer 2 description-extractor | 20 | 0 | 0 | 5.00 | 48.6 | 519 µs |

## VarSim comparison

VarSim's benchmark data is not in its released repository (version 2.0.1 focuses on the HGVS
toolkit). Instead, `tools/make_varsim_fixture.py` runs VarSim's `extract_with_positions`, built from a
clone of its repository, on our own test cases, and writes `tests/data/varsim_extract_results.json`:
993 entries, namely the 25 specification examples, description-extractor's 18 test cases, 500 random
short pairs, 300 single-change reads and 150 three-change reads. VarSim requires an e-mail address at
import time; the value does not affect extraction.

`tests/test_varsim.py` checks on this fixture that VarSim's descriptions give the observed sequence,
that ours do too, and that every difference between the two is a known kind. Of the 993 entries:

| agreement | entries |
|---|---|
| identical descriptions | 422 |
| several changes, VarSim one delins covering them | 486 |
| a duplication, VarSim an insertion of the same bases | 53 |
| an inversion, VarSim a delins of the same range | 23 |
| an insertion at a reference end, VarSim position 0 or after the last base | 7 |
| an insertion of a copy of the reference, VarSim the literal bases | 2 |
| unexplained | 0 |

Regenerate the fixture with a local build of VarSim:

```sh
git clone --depth 1 https://github.com/liu-sun/VarSim.git /tmp/VarSim
EMAIL=you@example.org pip install /tmp/VarSim
VARSIM_SOURCE=/tmp/VarSim PYTHONPATH=src:tests:tools python tools/make_varsim_fixture.py tests/data/varsim_extract_results.json
```
