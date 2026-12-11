# Testing and Evidence of Correctness

This file describes how I checked that the program is correct. There are four kinds of evidence:

1. **Hand-worked examples**: small cases I worked out on paper, so the right answer is known exactly.
2. **A known-answer test**: edited copies of a real sequence, where I made the changes myself.
3. **Comparison with a standard tool**: my pairwise scores against Biopython's.
4. **Built-in sanity checks**: rules that must hold for every alignment, checked automatically on every run.

## How to run the tests

All tests are cells in `aligner/spike_alignment.ipynb`. Each function is followed by a test cell that prints its result, with the expected answer written as a comment next to it. The sanity checks (section 4) run automatically inside `progressive_alignment` and stop the program with an error if any fails.

To run everything, follow the Quick Start in `README.md`: open the notebook in Jupyter and choose **Kernel → Restart Kernel and Run All Cells**. All results below come from that run (Python 3.15.0, about 5 seconds in total).

These are notebook test cells, not a separate automated test suite (such as `pytest`). They have to be read by eye, except for the sanity checks, which fail automatically.

## 1. Hand-worked examples (answer known exactly)

| Function | Test | Expected | Result |
| --- | --- | --- | --- |
| `load_blosum62` | look up four values | E/A = -1, W/W = 11, H/H = 8, 576 entries (24 × 24) | ✅ match |
| `check_sequence` | `"heag"` and `"HE AG\nKL"` | `HEAG` and `HEAGKL` (uppercase, spaces and line breaks removed) | ✅ match |
| `check_sequence` | empty sequence | stops with "Sequence empty_test is empty." | ✅ match |
| `check_sequence` | `"HEJAG"` | stops with "bad_letter_test has an unexpected letter J at position 3." | ✅ match |
| `read_fasta` | `toy_data.fasta`, where TOY3 is split over two lines | `[('TOY1', 'HEAG'), ('TOY2', 'HAG'), ('TOY3', 'HEG')]` | ✅ match |
| `read_fasta` | an ID that is not in the file | stops with "Accession TOY9 not found in file." | ✅ match |
| `needleman_wunsch` | `HEAG` vs `HAG`, gap -10, `show_grid=True` | my hand-filled score grid and trace grid, cell for cell; `HEAG / H-AG`, score 8 | ✅ match |
| `needleman_wunsch` | `HEAG` vs itself | no gaps, score 23 (8 + 5 + 4 + 6) | ✅ match |
| `percent_identity` | `HEAG / H-AG` | 100.0 | ✅ match |
| `percent_identity` | `HEAG / HKAG` | 75.0 (3 of 4 letters match) | ✅ match |
| `column_score` | letter E against column `["E", "-"]` | 5.0 (gap left out of the average) | ✅ match |
| `add_to_group` | add `HEG` to `HEAG / H-AG`, `show_grid=True` | my hand-filled Step 2 grid; `HEAG / H-AG / HE-G`, score 9 | ✅ match |
| `add_to_group` | add `HEAKG` to `HEAG / H-AG` (an "up" move) | a new column with a gap in both old rows: `HEA-G / H-A-G / HEAKG` | ✅ match |
| `alignment_score_check` | `H-AG` against `HEAG`, and a worse alignment `HA-G` | 8.0 (matches the grid) and 3.0 | ✅ match |
| `progressive_alignment` | the whole program on `toy_data.fasta` | rows `HEAG`, `HE-G`, `H-AG`; conservation 3, 2, 2, 3 | ✅ match |
| `progressive_alignment` | only one sequence | stops with "Need at least 2 sequences to align." | ✅ match |

**Note on the toy run.** `HEAG`-`HAG` and `HEAG`-`HEG` both have 100% identity. The tie is broken by the higher alignment score (9 vs 8), so the program joins `HEAG` and `HEG` first, which is a different order from my hand-worked example. The final three rows are still the same as my hand-worked answer, just in a different order.

## 2. Known-answer test: edited copies

`data/edited_copies.fasta` holds positions 301-350 of the SARS-CoV-2 spike and three copies I edited by hand:

| Copy | Changes (positions within the 50-letter piece) |
| --- | --- |
| `COPY1_SUBS` | G11W and E40F |
| `COPY2_DEL` | positions 20-22 (VQP) deleted |
| `COPY3_BOTH` | both changes |

Both substitutions score negative in BLOSUM62 (G/W = -2, E/F = -3), so they are real mismatches. The deletion sits between letters that do not repeat, so it has only one correct position.

**Expected:** the substitutions line up as mismatches (not gaps), and the deletion appears as three gaps together at columns 20-22.

**Result:** the same, correct alignment at all four gap penalties tested (-4, -8, -10, -12):
```
COPY1_SUBS  CTLKSFTVEKWIYQTSNFRVQPTESIVRFPNITNLCPFGFVFNATRFASV
COPY3_BOTH  CTLKSFTVEKWIYQTSNFR---TESIVRFPNITNLCPFGFVFNATRFASV
ORIGINAL    CTLKSFTVEKGIYQTSNFRVQPTESIVRFPNITNLCPFGEVFNATRFASV
COPY2_DEL   CTLKSFTVEKGIYQTSNFR---TESIVRFPNITNLCPFGEVFNATRFASV
```
✅ Column 11 (W/G) and column 40 (F/E) are mismatches, and the three deleted letters are gaps together in exactly the right place. The output files are `results/edited_alignment_gap4.fasta` to `..._gap12.fasta`.

**Limitation of this test:** it has only one deletion, placed where there is a single correct position. It does not show how the program handles deletions in repeated letters, or several deletions close together.

## 3. Comparison with a standard tool: Biopython

My pairwise scores were compared with Biopython's `PairwiseAligner`, using the same settings: global mode, the same BLOSUM62 matrix, and `open_gap_score = extend_gap_score = -10` (a linear gap penalty).

| Pair | My score | Biopython | Identity % |
| --- | --- | --- | --- |
| SARS-CoV-2 – SARS-CoV-1 | 5093 | 5093.0 | 77.8 |
| SARS-CoV-2 – HCoV-OC43 | 710 | 710.0 | 31.8 |
| SARS-CoV-2 – HCoV-HKU1 | 639 | 639.0 | 29.5 |
| SARS-CoV-1 – HCoV-OC43 | 656 | 656.0 | 33.5 |
| SARS-CoV-1 – HCoV-HKU1 | 626 | 626.0 | 31.8 |
| HCoV-OC43 – HCoV-HKU1 | 4462 | 4462.0 | 64.7 |

✅ All six scores match exactly, as does the `HEAG` vs `HAG` example (8). I compared **scores**, not gap positions, because when two alignments have the same score, my tie rule (diagonal, then up, then left) may choose a different one from Biopython's.

Biopython only does pairwise alignment, so this checks Step 1 (Needleman-Wunsch), not the progressive step.

## 4. Built-in sanity checks (run automatically)

These rules must hold for every alignment. `progressive_alignment` checks them on every run and stops with an error message if any fails:

| Check | What it catches |
| --- | --- |
| Every row of the final alignment has the same length | a traceback that added a letter to one row but not the others |
| Removing the gaps from each row gives back the original sequence exactly | lost, duplicated or shifted letters, including off-by-one mistakes in the grid |
| For every pairwise alignment, adding up the score column by column gives the score from the grid | a traceback that followed the wrong arrows |
| For every sequence added to the group, the same column-by-column score equals the score from the grid | the same, for the progressive step |

✅ All checks pass on all three datasets (toy, edited copies, and the four spike proteins). The column-by-column check is the only test of the progressive step's score that does not depend on my own hand-worked example.

## 5. Biological sanity check

For the real proteins there is no single correct alignment, so I also checked the results against what is already known about these viruses:

| Expectation | Result |
| --- | --- |
| SARS-CoV-2 is most similar to SARS-CoV-1 | ✅ 77.8% identity |
| HCoV-OC43 is most similar to HCoV-HKU1 | ✅ 64.7% |
| The two groups are only distantly related (about 30-35% identity) | ✅ 29.5-33.5% |
| The joining order starts with the two SARS viruses | ✅ SARS-CoV-2, SARS-CoV-1, HCoV-OC43, HCoV-HKU1 |
| The S2 part of the spike (second half) is more conserved than S1 (first half) | ✅ average conservation 2.7 vs 2.2 out of 4 |

These show the results are sensible, but they do not prove the alignment between the two groups is correct. That part of the alignment is the least reliable (see *Limitations* in `README.md`).

## What is not tested

* The progressive step is not compared with a standard multiple alignment tool such as Clustal Omega.
* There is no separate automated test suite. The function tests are notebook cells checked by eye; only the sanity checks fail automatically.
* Memory use was not measured.
* Unusual inputs, such as very short or very different sequences, were not tested beyond the error cases above.
