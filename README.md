# BINF6251 Final Project: Aligning Coronavirus Spike Proteins with Progressive Alignment and BLOSUM62

## Project Overview

**Research question:** Can a progressive alignment program I write, using Needleman-Wunsch and the BLOSUM62 scoring matrix, correctly align four human coronavirus spike proteins?

**Algorithm and algorithm class:** The algorithm class is **dynamic programming**. The program has two steps:
1. **Needleman-Wunsch global pairwise alignment** (Needleman & Wunsch, 1970), scored with the **BLOSUM62** substitution matrix (Henikoff & Henikoff, 1992) and a single (linear) gap penalty.
2. **Progressive multiple sequence alignment** (Feng & Doolittle, 1987): every pair of sequences is aligned, the most similar pair is joined first, and the remaining sequences are added one at a time. When a sequence is added to a group, each new letter is scored against the average BLOSUM62 score of the letters in that column (gaps left out).

Everything is written from scratch in Python. Biopython is used only to check my pairwise scores.

**Data:** protein sequences in FASTA format. The main dataset is the spike protein of four human coronaviruses from UniProt: SARS-CoV-2, SARS-CoV-1, HCoV-OC43 and HCoV-HKU1 (1,255 to 1,353 amino acids each).

**Main outputs:**
* A **similarity table**: alignment score and percent identity for every pair of sequences
* The **joining order** (a chain-shaped guide tree)
* The **multiple sequence alignment** as a FASTA file
* A **conservation plot**: how many of the four sequences share the same amino acid along the alignment

## Repository Structure

```
aligner/
    spike_alignment.ipynb          the whole program, with a test after each function
data/
    README.md                      where every data file comes from
    BLOSUM62.txt                   the scoring matrix
    toy_data.fasta                 three made-up sequences (hand-worked examples)
    edited_copies.fasta            a piece of the SARS-CoV-2 spike and three edited copies
    spike_proteins.fasta           the four real spike proteins
    extract_spike_proteins.ipynb   how spike_proteins.fasta was made (not needed to run)
results/                           everything the notebook writes
PROPOSAL.md                        Part 1: proposal
CONCEPT.md                         Part 2: conceptual progress report
IMPLEMENTATION.md                  Part 3: implementation progress report
TESTING.md                         evidence of correctness
FINAL_REFLECTION.md                Part 4: final reflection
requirements.txt                   Python packages needed
```

## Installation / Setup

**Requirements**
* **Python 3.** Tested with **Python 3.15.0** on macOS.
* **Git**, to clone the repository (or download it as a ZIP from GitHub instead).
* No other system-level tools are needed.

**Steps**

1. Clone the repository. The project is on the `review_copy` branch:
   ```
   git clone -b review_copy https://github.com/dlkasemire/BINF6251.git
   cd BINF6251
   ```
   Without Git: go to https://github.com/dlkasemire/BINF6251/tree/review_copy, click **Code → Download ZIP** and unzip it.

2. *(Optional)* Create a virtual environment so the packages do not affect your other projects:
   ```
   python3 -m venv venv
   source venv/bin/activate        # on Windows: venv\Scripts\activate
   ```

3. Install the three packages (Biopython, matplotlib and Jupyter):
   ```
   pip install -r requirements.txt
   ```

On macOS, use `python3` if `python` gives "command not found".

## Quick Start

**1. Open the notebook** (from the top folder of the repository):
```
jupyter notebook aligner/spike_alignment.ipynb
```
If `jupyter` is not found, use `python3 -m notebook aligner/spike_alignment.ipynb`.

**2. Run everything:** in the Jupyter menu, choose **Kernel → Restart Kernel and Run All Cells**. It takes about 5 seconds.

The notebook must run from inside `aligner/` (Jupyter does this automatically when you open it as above), because it reads the data with paths like `../data/BLOSUM62.txt`.

**Inputs** (all already in `data/`, nothing to download):
* `BLOSUM62.txt`, the scoring matrix
* `toy_data.fasta`, the hand-worked examples
* `edited_copies.fasta`, the known-answer test
* `spike_proteins.fasta`, the four spike proteins

**What you should see.** The notebook prints the result of each test as it goes. For the real data, near the end:
```
Runtime: 4.3 seconds
Joining order: ['SARS-CoV-2', 'SARS-CoV-1', 'HCoV-OC43', 'HCoV-HKU1']
Alignment length: 1388 columns
```
followed by the similarity table, with my scores next to Biopython's:
```
Pair                          My score  Biopython  Identity %
SARS-CoV-2 - SARS-CoV-1           5093     5093.0        77.8
SARS-CoV-2 - HCoV-OC43             710      710.0        31.8
SARS-CoV-2 - HCoV-HKU1             639      639.0        29.5
SARS-CoV-1 - HCoV-OC43             656      656.0        33.5
SARS-CoV-1 - HCoV-HKU1             626      626.0        31.8
HCoV-OC43 - HCoV-HKU1             4462     4462.0        64.7
```
and finally the conservation plot. Your runtime will differ slightly; every other number should match exactly.

**Output files** (written to `results/`):

| File | What it contains |
| --- | --- |
| `spike_alignment.fasta` | the alignment of the four spike proteins |
| `spike_alignment_similarity.csv` | score and percent identity for all 6 pairs |
| `spike_alignment_order.txt` | the joining order |
| `conservation_plot.png` | the conservation plot |
| `toy_alignment*` | the same three outputs for the hand-worked examples |
| `edited_alignment_gap4*` ... `_gap12*` | the edited copies aligned with gap penalties -4, -8, -10 and -12 |

**Tip for PyCharm users:** on my setup, PyCharm's "Run All" sometimes stalled between cells, even though running the cells one at a time worked. The notebook runs cleanly in Jupyter in the browser, as above.

## Usage and Options

### The main function

```python
group, order, similarity, counts = progressive_alignment(
    fasta_file, wanted_accessions, blosum_file, gap_penalty, output_file
)
```

| Argument | Required? | What it is |
| --- | --- | --- |
| `fasta_file` | yes | path to a FASTA file with UniProt-style headers (`>xx|ID|description`) |
| `wanted_accessions` | yes | list of IDs to align, for example `["P0DTC2", "P59594"]`. At least 2. |
| `blosum_file` | yes | path to the BLOSUM62 file |
| `gap_penalty` | yes | one negative number, used for every gap position. The project uses `-10`. |
| `output_file` | yes | where to save the alignment, for example `"../results/my_alignment.fasta"`. The similarity table and joining order are saved next to it, with `_similarity.csv` and `_order.txt` added to the name. |

It returns the aligned rows (`group`), the joining order (`order`), the similarity table (`similarity`) and the conservation counts (`counts`).

### Parameters that change the results
* **`gap_penalty`:** a smaller penalty (closer to 0) makes gaps cheaper, so the alignment uses more of them. A larger one makes the program prefer mismatches. BLOSUM62 scores range from -4 to +11, so with -10 a gap is always more costly than the worst single mismatch.
* **`wanted_accessions`:** which sequences are aligned, and how many. The joining order depends on which sequences are present.

### The other functions

| Function | What it does |
| --- | --- |
| `load_blosum62(file_path)` | reads the matrix into a dictionary, e.g. `score[("E", "A")]` is -1 |
| `read_fasta(file_path, wanted_accessions)` | reads the chosen sequences from a FASTA file |
| `check_sequence(sequence, name, score)` | cleans a sequence and stops if it is empty or has a letter not in BLOSUM62 |
| `needleman_wunsch(x, y, score, gap_penalty, show_grid=False)` | aligns two sequences; `show_grid=True` prints the score and trace grids |
| `percent_identity(aligned_x, aligned_y)` | identical columns divided by the length of the shorter sequence |
| `compare_all_pairs(sequences, score, gap_penalty)` | aligns every pair |
| `choose_join_order(names, similarity)` | most similar pair first, then the closest remaining sequence; ties broken by the higher score |
| `column_score(column, letter, score, gap_penalty)` | average BLOSUM62 score of a letter against a column, gaps left out |
| `add_to_group(group, new_sequence, score, gap_penalty, show_grid=False)` | aligns a new sequence to an existing group |
| `alignment_score_check(old_rows, new_row, score, gap_penalty)` | recomputes a score column by column, used as a check |
| `conservation(group)` | for each column, how many rows share the most common letter |

### More examples

Align two sequences and see the grid, as worked by hand:
```python
score = load_blosum62("../data/BLOSUM62.txt")
print(needleman_wunsch("HEAG", "HAG", score, -10, show_grid=True))
```

Align only the two SARS viruses with a different gap penalty:
```python
group, order, similarity, counts = progressive_alignment(
    "../data/spike_proteins.fasta",
    ["P0DTC2", "P59594"],
    "../data/BLOSUM62.txt",
    -8,
    "../results/sars_only_gap8.fasta",
)
```

To use your own sequences, put them in a FASTA file with headers in the UniProt layout (`>sp|MYID|any description`), then pass your IDs as `wanted_accessions`.

## Limitations and Assumptions

**Assumptions**
* Inputs are **protein** sequences in one-letter codes. Every letter must be in BLOSUM62 (the 20 standard amino acids plus B, Z, X and `*`); lowercase letters, spaces and line breaks are cleaned automatically.
* FASTA headers must have the ID between the first and second `|` (`>sp|P0DTC2|...`). A plain header like `>seq1` is not supported.
* The alignment is **global**: every letter of every sequence is included, so it suits sequences that are related along their whole length.

**Known limitations**
* **Chain-shaped joining order.** Sequences are added one at a time, so the two common-cold viruses are never aligned with each other first. HCoV-OC43 is placed against the SARS pair, where only about 33% of letters are identical, and gaps placed at that step can never be moved later ("once a gap, always a gap"). The part of the alignment between the SARS group and the common-cold group is therefore the least reliable.
* **Single gap penalty.** A gap of 3 costs the same as three separate gaps, so the program does not prefer keeping real insertions and deletions together. In my tests a 3-letter deletion still stayed together, but this was only one example.
* **Percent identity ignores extra letters.** It divides by the shorter sequence's length, so a sequence with a deletion can score 100% against the full one. This affects the joining order (see `IMPLEMENTATION.md`).
* **Scalability.** Time and memory grow with the product of the sequence lengths (O(n × m)). Four spike proteins take about 5 seconds, but whole genomes or many sequences would be far too slow in plain Python.
* **No single correct answer.** For real proteins there is no answer key, so the results are checked against Biopython and known relationships, not against a "true" alignment.
* Ties between equally good alignments are broken by a fixed rule (diagonal, then up, then left), so another tool may place some gaps differently with the same score.

## Evidence of Correctness

Full details are in [TESTING.md](TESTING.md). In short:
* **Hand-worked examples:** the program reproduces my hand-filled grids, alignments and scores exactly.
* **Known-answer test:** in edited copies of a piece of the SARS-CoV-2 spike, the substitutions and the 3-letter deletion appear exactly where I put them, at all four gap penalties tested.
* **Comparison with a standard tool:** my pairwise scores match Biopython's `PairwiseAligner` for all 6 pairs of spike proteins.
* **Known biology:** the close relatives come out as the most similar pairs (77.8% and 64.7%), with 29.5-33.5% between the groups.
* **Built-in sanity checks** on every run: all rows have the same length, removing the gaps gives back each original sequence, and every score recomputed column by column matches the score from the grid.

## Project Documents
* [PROPOSAL.md](PROPOSAL.md): Part 1, the proposal
* [CONCEPT.md](CONCEPT.md): Part 2, the conceptual progress report
* [IMPLEMENTATION.md](IMPLEMENTATION.md): Part 3, the implementation progress report
* [TESTING.md](TESTING.md): evidence of correctness
* [FINAL_REFLECTION.md](FINAL_REFLECTION.md): Part 4, the final reflection, including the generative AI disclosure

## References
* Feng, D.-F., & Doolittle, R. F. (1987). Progressive sequence alignment as a prerequisite to correct phylogenetic trees. *Journal of Molecular Evolution*, 25, 351-360.
* Henikoff, S., & Henikoff, J. G. (1992). Amino acid substitution matrices from protein blocks. *Proceedings of the National Academy of Sciences*, 89(22), 10915-10919.
* Needleman, S. B., & Wunsch, C. D. (1970). A general method applicable to the search for similarities in the amino acid sequence of two proteins. *Journal of Molecular Biology*, 48(3), 443-453.
* The UniProt Consortium. (2023). UniProt: the Universal Protein Knowledgebase in 2023. *Nucleic Acids Research*, 51(D1), D523-D531.
