# Implementation Progress Report: Aligning Coronavirus Spike Proteins with Progressive Alignment and BLOSUM62

## Project Snapshot

**Research question:** Can a progressive alignment program I write, using Needleman-Wunsch and the BLOSUM62 scoring matrix, correctly align four human coronavirus spike proteins?

**Algorithm:** Dynamic programming, in two steps:
1. **Needleman-Wunsch global pairwise alignment**, scored with BLOSUM62 and a single (linear) gap penalty of -10.
2. **Progressive multiple sequence alignment**: align every pair, join the most similar pair first, then add the remaining sequences one at a time, scoring each new letter against the average BLOSUM62 score of a column (gaps left out).

**Current implementation status:** Every function in my pseudocode is implemented and working. The program runs end to end on three datasets: made-up sequences I aligned by hand, edited copies of a piece of the SARS-CoV-2 spike, and the four real spike proteins. On the real data, all six pairwise scores match Biopython exactly, the close relatives come out as the most similar pairs, and the full run takes about 4 seconds. A few outputs and one planned check are still missing (see *What Is Implemented*).

## What Is Implemented

All code is in one notebook, `aligner/spike_alignment.ipynb`. Each function has its own cell, followed by a cell that tests it.

| Pseudocode function | Status | Notes |
| --- | --- | --- |
| 1. `read_fasta` | Implemented | Returns sequences in the order they were asked for |
| 2. `load_blosum62` | Implemented | |
| 3. `check_sequence` | Implemented | Stops with `ValueError` and the planned messages |
| 4. `needleman_wunsch` | Implemented | Optional `show_grid=True` prints the score and trace grids |
| 5. `percent_identity` | Implemented | Takes 2 inputs instead of 4 (see below) |
| 6. `compare_all_pairs` | Implemented | Stores score, identity and the aligned rows |
| 7. `choose_join_order` | Implemented | Added a tie rule (see below) |
| 8. `column_score` | Implemented | |
| 9. `add_to_group` | Implemented | Optional `show_grid=True` |
| 10. `conservation` | Implemented | |
| 11. `progressive_alignment` | Partly implemented | Runs everything and saves the alignment, but does not yet save the similarity table or joining order to files |
| Conservation plot | Implemented | 25-column moving average, saved as a PNG |

**Still missing:**
* Saving the similarity table and joining order to files in `results/` (they are printed in the notebook for now).
* The planned check that adding up the score of each column of a returned alignment gives the returned score.
* Comparison with Clustal Omega (planned if time allows).

### Deviations from my pseudocode
* **Notebook instead of a Python package.** My planned structure had separate `.py` files in `aligner/`. Our instructor encouraged us to work in Jupyter notebooks, so all functions are in one notebook. This also made it easy to test each function right after writing it and helped me keep my work organized.
* **`percent_identity(aligned_x, aligned_y)`** takes only the two aligned rows. The original lengths are worked out by removing the gaps, so the original sequences do not need to be passed in.
* **Tie rule in `choose_join_order`.** My pseudocode did not say what to do when two pairs have the same percent identity. This happened in my very first test (see *Initial Observations*), so ties are now broken by the higher alignment score. In code, pairs are compared as `(identity, score)`.
* **First pair is reused, not aligned again.** `compare_all_pairs` stores each pair's aligned rows, and `progressive_alignment` starts the group from them. Because each pair is stored only once, under the order the names appear in the file, the code checks which way round the pair was stored and swaps the rows if needed.
* **New helper `save_fasta`** writes the alignment with 60 characters per line.
* **`show_grid` option** on both grid functions prints the grids so they can be compared with my hand-worked examples.
* **`progressive_alignment` creates the `results/` folder** if it does not exist, and returns the conservation counts as well as the alignment.

## Prototype Demo Description

**What to run:** `aligner/spike_alignment.ipynb`, from top to bottom (**Run All**).

**Setup:**
```
git clone -b review_copy https://github.com/dlkasemire/BINF6251.git
cd BINF6251
pip install -r requirements.txt
jupyter notebook aligner/spike_alignment.ipynb
```
The notebook must be run from inside the `aligner/` folder (Jupyter does this by default), because it reads data with paths like `../data/BLOSUM62.txt`.

**Input files (all in `data/`):**
* `BLOSUM62.txt`: the scoring matrix
* `toy_data.fasta`: three made-up sequences
* `edited_copies.fasta`: a 50-letter piece of the SARS-CoV-2 spike and three edited copies
* `spike_proteins.fasta`: the four real spike proteins

**Output files (written to `results/`):**
* `toy_alignment.fasta`: alignment of the made-up sequences
* `edited_alignment_gap4.fasta`, `..._gap8`, `..._gap10`, `..._gap12`: the edited copies aligned with four gap penalties
* `spike_alignment.fasta`: the final alignment of the four spike proteins
* `conservation_plot.png`: the conservation plot

**Example output.** The real run prints:
```
Runtime: 4.3 seconds
Joining order: ['SARS-CoV-2', 'SARS-CoV-1', 'HCoV-OC43', 'HCoV-HKU1']
Alignment length: 1388 columns
```
and the similarity table with the Biopython check:
```
Pair                          My score  Biopython  Identity %
SARS-CoV-2 - SARS-CoV-1           5093     5093.0        77.8
SARS-CoV-2 - HCoV-OC43             710      710.0        31.8
SARS-CoV-2 - HCoV-HKU1             639      639.0        29.5
SARS-CoV-1 - HCoV-OC43             656      656.0        33.5
SARS-CoV-1 - HCoV-HKU1             626      626.0        31.8
HCoV-OC43 - HCoV-HKU1             4462     4462.0        64.7
```

## Data Documentation

Full details are in `data/README.md`. In short:

* **Nature and origin:** `spike_proteins.fasta` holds four reviewed (Swiss-Prot) spike proteins from UniProt: SARS-CoV-2 (P0DTC2, 1,273 amino acids), SARS-CoV-1 (P59594, 1,255), HCoV-OC43 (P36334, 1,353) and HCoV-HKU1 (Q0ZME7, 1,351). They were extracted from a file of 2,287 coronavirus spike sequences provided by the course instructor, using `data/extract_spike_proteins.ipynb`. They can also be downloaded directly from UniProt. `BLOSUM62.txt` was exported from Biopython's built-in copy of the matrix. `toy_data.fasta` and `edited_copies.fasta` I made myself.
* **Preprocessing:** only the extraction of the four sequences. When reading, `check_sequence` converts to uppercase, removes spaces and line breaks, and checks every letter is in BLOSUM62. All four real sequences contain only the 20 standard amino acids.
* **Ground truth:**
  * `toy_data.fasta`: my hand-worked grids, alignments and scores.
  * `edited_copies.fasta`: the positions of the changes I made (G11W, E40F, and VQP deleted at positions 20-22).
  * Real data: there is no single correct alignment. I use three things instead: Biopython's scores for the six pairs, the known close relationships (SARS-CoV-2 with SARS-CoV-1, OC43 with HKU1), and the expected identity between the two groups (about 30-35%).

## Initial Observations

**The algorithm behaves as expected on simple examples.**
* `HEAG` vs `HAG` reproduces my hand-filled score grid and trace grid cell for cell, giving `HEAG / H-AG` with score 8. Biopython also gives 8.
* Adding `HEG` to that group reproduces my hand-worked Step 2 grid, giving `HEAG / H-AG / HE-G` with score 9.
* A sequence aligned with itself gets no gaps and 100% identity.
* The error messages for an empty sequence, an unexpected letter and a missing accession all appear as planned.

**Edited copies.** At all four gap penalties (-4, -8, -10, -12), the two substitutions lined up as mismatches and the three deleted letters appeared as three gaps together, exactly where I deleted them. In my risk log, I was worried that a single gap penalty might break up a deletion. That did not happen here, although this was only one short deletion between letters that do not repeat.

**Real data.**
* All six pairwise scores match Biopython exactly.
* SARS-CoV-2 is closest to SARS-CoV-1 (77.8% identity), and HCoV-OC43 is closest to HCoV-HKU1 (64.7%). The four cross-group pairs are 29.5-33.5%, inside the 30-35% my proposal expected. OC43-HKU1 is slightly below the 65-78% range I gave for close relatives.
* The joining order is SARS-CoV-2, SARS-CoV-1, HCoV-OC43, HCoV-HKU1. As predicted in my progress report (Risk 6), OC43 is added third, against the SARS pair at 33.5% identity, before it is ever aligned with HKU1.
* The final alignment has 1,388 columns. 297 of them (21%) have the same amino acid in all four sequences, but no stretch of 10 or more columns in a row is identical in all four.
* The conservation plot shows the second half of the alignment is more conserved than the first: the average count is 2.2 out of 4 in the first half and 2.7 in the second. The most conserved stretch is around column 1,100 (about position 989 in SARS-CoV-2) and the least conserved around column 154 (about position 150). This fits the general picture that the S2 part of the spike (membrane fusion) changes less than the S1 part (binding to host cells). Because the alignment between the SARS group and the common-cold group is the least reliable part, I treat these patterns as what my alignment shows, not as firm biological conclusions.

**Surprising behavior.**
* **Ties appeared immediately.** In the toy data, `HEAG`-`HAG` and `HEAG`-`HEG` both have 100% identity, because each shorter sequence is fully contained in `HEAG`. This is why I added the tie rule. With it, the program joins `HEAG` and `HEG` first, which is a different order from my hand-worked example. The final three rows were still the same as my hand-worked answer, just in a different order.
* **Percent identity ignores extra letters.** In the edited copies, the program joined `COPY1_SUBS` and `COPY3_BOTH` first, not `ORIGINAL` and `COPY1_SUBS`. `COPY3_BOTH` is `COPY1_SUBS` with three letters deleted, so all 47 of its letters match: 100%. Dividing by the shorter sequence's length does not count the deletion against it. This is Risk 5 from my progress report showing up in real output.
* **A higher score does not mean more similar.** In the toy data, `HAG`-`HEG` has the highest score (13) but the lowest identity (66.7%), because it needs no gaps. This is why the joining order uses identity, not score.

**Performance.** The full run on the four spike proteins (8 grids of about 1.7 million cells each) took 4.3 seconds in plain Python on my laptop. My pitfall scan worried this might be slow. It is not a problem at this size. I have not measured memory use yet.

## Reflection on Changes and Challenges

**Where the implementation diverged from the plan.** The algorithm itself follows the pseudocode closely. The changes were practical: a notebook instead of separate files, a tie rule that the pseudocode was missing, reusing the first pair's alignment, and a few small changes to function inputs and outputs (listed under *Deviations*).

**Key challenges.**
* **Off-by-one indexing.** The grid has one extra row and column for the start edge, so row `i` matches letter `i - 1`. Comparing the program's grid with my hand-filled grid, cell by cell, was the fastest way to be sure this was right.
* **Small Python mistakes while learning.** For example, I first wrote `line.strip("/n")` (a slash instead of a backslash), which left the newline in place, and I saved an empty list instead of the header letters. Testing each stage of `load_blosum62` separately made these easy to find.
* **File paths.** The notebook is inside `aligner/` and the data is in `data/`, so every path starts with `../`. Getting this wrong gives a "file not found" error.
* **Ties and pair order.** Both came up only once real code ran on real examples. Neither was in my pseudocode.
* **Setting up GitHub for review.** My earlier parts did not use a pull request, which made them hard to review. For this part, all work is on the `review_copy` branch with an open pull request into `main`.

**Decisions to keep the project manageable.**
* Four sequences only, and only the spike protein, not whole genomes.
* A single gap penalty instead of separate opening and extending penalties.
* A chain-shaped joining order (one sequence added at a time) instead of joining the two pairs and then aligning group against group.
* A small extract of the four sequences in `data/` instead of the full 2,287-sequence file.

## Next Steps

**Additional features and refactoring**
* Save the similarity table and joining order to `results/` (for example as CSV and text files), as planned in Function 11.
* Tidy the notebook, and add a short Markdown explanation above each function.
* If time allows, add group-to-group alignment so the two close pairs are aligned first and then joined, and compare the result with the current chain.

**More robust testing and validation**
* Add the planned score check: adding up the score of each column of a returned alignment should equal the returned score.
* Compare the final alignment with Clustal Omega on the same four sequences.
* Measure memory use for one real pairwise alignment.
* Look more closely at the most and least conserved regions in the alignment.

**Documentation and Quick Start**
* Write a Quick Start section in the main `README.md`: install, open the notebook, Run All, where to find the outputs.
* Finish the final report, including the results above and the limitations (chain-shaped order, single gap penalty, percent identity method).
* Merge the `review_copy` branch into `main` after the final review.

## Appendix: Generative AI Usage

**Tool:** Claude Opus 5.5 (Anthropic), used through the Claude app.

**How it was used at this stage:**
* **Understanding before coding.** Used Claude to do a recap of the project step by step: what alignment and gaps mean, how BLOSUM62 scores work, and filling in the Needleman-Wunsch grid and traceback for `HEAG` vs `HAG` one cell at a time, where I worked out the cells myself.
* **Writing the code.** For `load_blosum62`, Claude explained the Python pieces (`strip`, `split`, `startswith`, dictionaries, `int`) and I wrote the stages myself. Claude corrected my mistakes and I edited the final version. I ran every test in my notebook and compared the results with my hand-worked examples and with Biopython.
* **Data.** Claude exported `BLOSUM62.txt` from Biopython, extracted the four spike sequences from the course file (I then recreated this with my own extraction notebook), and designed the edited copies of the SARS-CoV-2 piece.
* **Checking results.** Claude ran the same code on the same data on its side, so I could compare my outputs with an independent run. All outputs matched.

**How it influenced the implementation:** 
I designed the project, chose the data, and worked with Claude to write the proposal, pseudocode and reports. To understand the algorithm, I worked through the Needleman-Wunsch grid and traceback by hand. Based on my pseudocode, I wrote the initial code for `load_blosum62` and `check_sequence` myself, then worked with Claude to write most of the final code, including the test code, with Claude explaining each part. I ran every test and checked each result against my hand-worked examples and Biopython, ran the edited-copies test at four gap penalties, and ran the clean-clone test of the Quick Start. Claude also suggested the tie rule, reusing the first pair's alignment, the `show_grid` option and the `save_fasta` helper. All results reported here come from my own runs of the notebook.
