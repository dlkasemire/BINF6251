# Final Reflection: Aligning Coronavirus Spike Proteins with Progressive Alignment and BLOSUM62

## What Went Right

### Technical and process successes

**Testing on tiny examples first.** Before writing any code, I filled in the Needleman-Wunsch grid and traceback for `HEAG` vs `HAG` by hand, cell by cell. When the code was ready, I printed its grids with `show_grid=True` and compared them with my paper version. They matched exactly. This was the most useful decision in the project. It caught indexing mistakes early, and it meant I trusted the program before running it on real proteins.

**Building and testing one function at a time.** Each function in the notebook is followed by a cell that tests it. When something went wrong, I knew exactly which step to look at.

**Choosing data with a known answer.** I picked four spike proteins whose relationships are already known. Two pairs of close relatives (SARS-CoV-2 with SARS-CoV-1, and HCoV-OC43 with HCoV-HKU1) that are very different from each other. That gave me a way to check the real results, and the program found both pairs (77.8% and 64.7% identity, compared with about 30% between the groups).

**Edited copies as a known-answer test.** For real proteins there is no answer key. By editing a 50-letter piece of the SARS-CoV-2 spike myself (two substitutions and a 3-letter deletion), I created one. The program placed every change correctly at all four gap penalties I tried.

**Checking against Biopython.** My pairwise scores matched Biopython's for all six pairs of spike proteins. Using Biopython's own copy of BLOSUM62 meant any difference would have had to come from my code.

**Built-in sanity checks.** Every run checks that all rows are the same length, that removing the gaps gives back each original sequence, and that the score recomputed column by column matches the grid's score. These run automatically, so they protect every future run, not just the ones I checked by eye.

**Testing the Quick Start on a clean clone.** I downloaded the project into a new folder, set up a new Python environment, installed the packages from `requirements.txt` and ran the notebook. It reproduced my results exactly, so I know someone else can run it too.

**Using a pull request for review.** In earlier parts, reviewers found my work hard to comment on because I had not used a pull request. For Parts 3 and 4, I worked on a separate branch with a pull request, and reviewers could comment on specific lines. Their feedback was detailed and useful.

### Personal learning successes
* I now understand how dynamic programming fills a grid: each cell only needs its three neighbors, so the best alignment is built from the best answers to smaller problems.
* I understand why BLOSUM62 is better than +1/-1 for proteins. It scores swaps by how often they happen in real proteins.
* I learned to write and run Python in Jupyter notebooks, including reading files, dictionaries and functions.
* I learned to use Git and GitHub properly: branches, commits, pushing, pull requests, cloning, and resolving a rejected push by merging.
* I learned to make a project reproducible: documenting the data, writing a README with a Quick Start, and testing it from a fresh copy.

## What Went Wrong or Was Hard

### Challenges and missteps
* **Understanding the grid at first.** I found it hard to see how each cell was filled, and which neighbor each calculation used (for example, why the edge values like -20 and -30 seemed unused). Going through it one cell at a time, slowly, is what made it click.
* **Small Python mistakes.** For example, I wrote `line.strip("/n")` (a slash instead of a backslash), which left the newline in each line, and I first saved an empty list instead of the header letters. Testing each stage separately helped me find these.
* **File paths.** The notebook is in `aligner/` and the data is in `data/`, so every path needs `../`. Getting this wrong gives "file not found" errors.
* **Git and GitHub.** Branches, pull requests and the difference between `main` and my working branch were confusing at first. At one point I edited a submitted report after the deadline and had to restore it. Later, a push was rejected because of a change on GitHub, and I had to merge.
* **PyCharm's "Run All" stalled.** Running the notebook cell by cell worked, but "Run All" in PyCharm kept getting stuck between cells. Running it in Jupyter in the browser worked perfectly (all cells in about 4 seconds), so the problem was PyCharm, not the code.
* **Ties and edge cases my pseudocode did not cover.** In my first toy test, two pairs were both at 100% identity, and my pseudocode did not say which to join first. I added a tie rule (higher alignment score wins).
* **Percent identity ignores missing letters.** Because I divide by the shorter sequence's length, a sequence with a deletion can score 100% against the full one. This changed the joining order in my edited-copies test. A reviewer suggested dividing by the alignment length instead.

### What I would do differently
* Set up the branch and pull request at the very start of the project.
* Start coding earlier, so there is more time for improvements at the end.
* Put the functions in `.py` files from the beginning, imported into a notebook, with tests that run on their own (with `pytest`). Two reviewers suggested this, and it is much easier to do at the start than to change later.
* Decide on the percent identity method more carefully, since it affects the joining order.

### Personal learning obstacles
My biggest obstacle was learning several new things at once: BLOSUM62, progressive alignment, Python, Git, and Jupyter in PyCharm. At times I felt lost, especially when many changes were needed at once. What helped was slowing down and going step by step: one grid cell at a time, one function at a time, one Git step at a time, and checking each step before moving on. Asking for things to be explained more simply, and saying when I did not understand, also helped. Where I could not fix a problem directly (PyCharm's "Run All"), I found a way around it (running in Jupyter in the browser) and documented it in the README.

## Algorithmic Lessons

**Dynamic programming fits this problem well.** Trying every possible way of placing gaps is impossible for 1,300-letter proteins, but the grid finds the best alignment by solving small pieces first. Each cell depends only on three neighbors, so the method is simple to check by hand on small examples.

**The cost is manageable at this size.** Time and memory grow with the product of the two lengths (O(n × m)). Each spike pair is about 1.7 million cells, and the whole run (about 8 grids) took only about 4-5 seconds in plain Python. That was faster than I expected in my proposal. But whole genomes (about 30,000 letters) would be far too large.

**Progressive alignment is a trade-off.** It is fast and simple, but it is greedy: once a gap is placed, it is never moved. Because my program adds one sequence at a time, HCoV-OC43 was aligned against the SARS pair (about 33% identity) before ever being compared with HCoV-HKU1, its close relative. So the part of the alignment between the two groups is the least reliable. Joining the two close pairs first and then aligning group against group would be more accurate, but more complex to build.

**Accuracy vs. implementation complexity.** I chose a single gap penalty, a chain-shaped joining order and no refinement step to keep the code simple enough to build and check by hand. Each of these makes the alignment less realistic than standard tools like Clustal Omega, which use separate gap opening and extending penalties, a full guide tree and refinement. For my close pairs, the simpler method worked well; for the distant groups, it is less reliable.

**Surprises compared with class.**
* In class we used +1/-1 scoring. With BLOSUM62, the scores vary a lot (from -4 to +11), so the gap penalty has to be chosen to fit them. A gap penalty that works for +1/-1 would not make sense here.
* Ties came up immediately, even in tiny examples, so a fixed rule for breaking them is essential.
* A higher alignment score does not always mean more similar: in my toy data, `HAG`-`HEG` had the highest score but the lowest identity, because it needed no gaps.
* How percent identity is calculated changes the results more than I expected.

## Future Directions
* **Join the two close pairs first, then combine the groups**, instead of adding one sequence at a time. This needs a group-to-group alignment function.
* **Use separate gap opening and extending penalties** (for example, BLAST's 11 and 1), so real insertions and deletions stay together.
* **Compare my alignment with Clustal Omega** on the same four sequences.
* **Divide percent identity by the alignment length**, as a reviewer suggested, and compare the two methods.
* **Measure memory use** with `tracemalloc`, as a reviewer suggested.
* **Split the code into `.py` files** imported into a main notebook, with automated `pytest` tests, as two reviewers suggested.
* **Try a different substitution matrix** (such as BLOSUM45) for very different sequences.
* **Use more sequences**, such as other coronaviruses, to see how the method scales.
* **Integrate into a larger pipeline**: the aligned FASTA output could be used to build a phylogenetic tree or to study conserved regions in more detail.

## Generative AI Disclosure

**Tool:** Claude Opus 5.5 (Anthropic), used through the Claude app.

**Summary:** I designed the project, chose the data, and worked with Claude to write the proposal, pseudocode and reports. To understand the algorithm, I worked through the Needleman-Wunsch grid and traceback by hand. Based on my pseudocode, I wrote the initial code for `load_blosum62` and `check_sequence` myself, then worked with Claude to write most of the final code, including the test code, with Claude explaining each part. I ran every test and checked each result against my hand-worked examples and Biopython, ran the edited-copies test at four gap penalties, and ran the clean-clone test of the Quick Start. Claude also suggested the tie rule, reusing the first pair's alignment, the `show_grid` option and the `save_fasta` helper. All results reported here come from my own runs of the notebook.

**How Claude was used, by area:**
Generative AI Disclosure

Tool: Claude Opus 5.5 (Anthropic), used through the Claude app.

## Generative AI Disclosure

**Tool:** Claude Opus 5.5 (Anthropic), used through the Claude app.

**How I used it:** I designed the project, chose the data, and worked with Claude to write the proposal, pseudocode and reports. Claude explained BLOSUM62 and progressive alignment, which were new to me, and helped me change the project from my original Alpha-variant mutation finder. To understand the algorithm, I worked through the Needleman-Wunsch grid and traceback by hand. Based on my pseudocode, I wrote the initial code for `load_blosum62` and `check_sequence` myself, then worked with Claude to write most of the final code, including the test code, with Claude explaining each part. Claude also suggested the tie rule, reusing the first pair's alignment, the `show_grid` option and the `save_fasta` helper, and helped prepare the data files, set up GitHub, fix the PyCharm and Git problems, and draft the documentation and my replies to reviewers, which I then edited. I ran every test and checked each result against my hand-worked examples and Biopython, ran the edited-copies test at four gap penalties, and ran the clean-clone test of the Quick Start. All results reported here come from my own runs of the notebook.

**Example prompts:**
* "I need to understand progressive alignment and how to use BLOSUM62 to align a few protein sequences. What is BLOSUM62, and how is it different from scoring +1 for a match and -1 for a mismatch?"
* "How does Needleman-Wunsch change when I use BLOSUM62?"
* "How do I align a new sequence to a group of sequences that are already aligned?"
* "How will I know my alignment is correct?"
* "What mistakes am I likely to make, remember I am a beginner?"
* "Can we work through the pseudocode? I need to understand every part?"

**What I learned from using it:** asking Claude to slow down and explain one step at a time worked much better than asking for every explanation at once. I also learned to check its output myself. Every result in this project was confirmed against my own hand-worked examples, Biopython, or the built-in checks.
