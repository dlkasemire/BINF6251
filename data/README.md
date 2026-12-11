# Data

All files the project needs are in this folder. Nothing needs to be downloaded to run the notebook.

| File | What it is | Used for |
| --- | --- | --- |
| `BLOSUM62.txt` | BLOSUM62 substitution matrix | Scoring every pair of amino acids |
| `toy_data.fasta` | Three made-up sequences | Checking the code against hand-worked examples |
| `edited_copies.fasta` | A 50-letter piece of the SARS-CoV-2 spike and three edited copies | Testing with a known answer |
| `spike_proteins.fasta` | Spike proteins of four human coronaviruses | The real run |
| `extract_spike_proteins.ipynb` | Notebook that made `spike_proteins.fasta` | Only needed to regenerate that file |

## BLOSUM62.txt
The BLOSUM62 substitution matrix (Henikoff & Henikoff, 1992), exported from Biopython's built-in copy (`Bio.Align.substitution_matrices`), which comes from NCBI. Scores are whole numbers in the standard NCBI layout: 24 letters (the 20 standard amino acids plus B, Z, X and `*`) across the top and down the side. The same matrix is available directly from NCBI: https://ftp.ncbi.nlm.nih.gov/blast/matrices/BLOSUM62

Using Biopython's copy means my scores and Biopython's scores come from exactly the same matrix, so any difference in the score check would come from my code.

## toy_data.fasta
Three short made-up sequences: `HEAG`, `HAG` and `HEG`. These are the sequences I aligned by hand on paper, so the correct grids, alignments and scores are known. The headers use the same `>xx|NAME|description` layout as UniProt, so the same code reads both. `TOY3` is split over two lines on purpose, to check that the code joins sequence lines correctly.

## edited_copies.fasta
Positions 301-350 of the SARS-CoV-2 spike (P0DTC2), plus three copies I edited by hand:

| Name | Changes (positions within the 50-letter piece) |
| --- | --- |
| `ORIGINAL` | none |
| `COPY1_SUBS` | G11W and E40F (two substitutions) |
| `COPY2_DEL` | positions 20-22 (VQP) deleted |
| `COPY3_BOTH` | both changes |

Because I made the changes myself, I know exactly where the mismatches and gaps should appear. The deletion was placed between letters that do not repeat, so it has only one correct position.

## spike_proteins.fasta
The spike protein sequences of four human coronaviruses from UniProt (The UniProt Consortium, 2023). All four are reviewed (Swiss-Prot) entries.

| Accession | Virus | Length (amino acids) |
| --- | --- | --- |
| P0DTC2 | SARS-CoV-2 | 1,273 |
| P59594 | SARS-CoV-1 | 1,255 |
| P36334 | HCoV-OC43 | 1,353 |
| Q0ZME7 | HCoV-HKU1 (isolate N5) | 1,351 |

**How this file was made:** The full UniProt file of 2,287 coronavirus spike glycoproteins was provided by my professor as course data for BINF6251. That file is too large to include and only four of its sequences are used, so I extracted those four into `spike_proteins.fasta` with `extract_spike_proteins.ipynb`, keeping their original UniProt headers and sequences unchanged.

**To get the same sequences without the full file:** download each entry from UniProt as FASTA (for example https://rest.uniprot.org/uniprotkb/P0DTC2.fasta) and combine the four into one file.

**Preprocessing:** none beyond the extraction. When the notebook reads the sequences, `check_sequence` converts letters to uppercase, removes spaces and line breaks, and stops if any letter is not in BLOSUM62. All four sequences contain only the 20 standard amino acids.

**License:** UniProt data is available under the Creative Commons Attribution 4.0 (CC BY 4.0) license.