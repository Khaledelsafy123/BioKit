# BioKit — API & Behavior Contract

**Course:** Bioinformatics Algorithms  
**Semester:** Fall 2026–2027  
**Project:** BioKit — Integrated Bioinformatics Toolkit  
**Python:** 3.10+  
**Runtime dependencies:** Python Standard Library only  
**Submission Date:** December 15, 2026

---

## 1. Project Overview

BioKit is a Python package integrating seven Bioinformatics algorithm labs into one toolkit.

The package provides:
- Seven algorithm modules.
- An interactive REPL.
- A command-line interface (CLI).
- An integrated analysis pipeline.
- Automated regression tests using `unittest`.

The main objective is to provide reusable algorithms, consistent interfaces, and a deterministic integrated report.

## 2. Project Structure

```text
BioKit/
│
├── data/
│   ├── example.fasta
│   ├── motif_example.txt
│   └── permutation.txt
│
├── src/
│   └── biotoolkit/
│       ├── __init__.py
│       ├── __main__.py
│       ├── cli.py
│       ├── repl.py
│       ├── pipeline.py
│       ├── lab1_dna.py
│       ├── lab2_ops.py
│       ├── lab3_pdp_brute.py
│       ├── lab4_pdp_bb.py
│       ├── lab5_motif_score.py
│       ├── lab6_motif_search.py
│       └── lab7_rearrangements.py
│
├── tests/
│   ├── test_labs.py
│   └── test_pipeline.py
│
├── .gitignore
├── contract.md
├── README.md
├── pyproject.toml
├── report.txt
└── report_cli.txt
```

## 3. Module Responsibilities and Public APIs

The following signatures use the parameter names and default values in the submitted source code.

### 3.1 Lab 1 — DNA Operations

**Module:** `biotoolkit.lab1_dna`

Responsible for fundamental DNA sequence operations.

- `complement(sequence)` — Returns the complementary DNA strand.
- `reverse_complement(sequence)` — Returns the reverse complement.
- `gc_content(sequence)` — Calculates the GC fraction.
- `hydrogen_bonds(sequence)` — Calculates the number of hydrogen bonds.
- `is_palindromic_site(sequence)` — Checks whether a DNA site is palindromic.
- `find_sites(sequence, pattern)` — Finds restriction-site occurrences.
- `most_gc_rich_window(sequence, window_size=20)` — Returns the highest-GC window as `(start_index, window, gc_fraction)`.
- `parse_fasta(text)` — Parses FASTA text into a dictionary of sequence names and sequences.
- `storage_mb(n_bases, bits=2)` — Estimates DNA storage requirements in megabytes.

### 3.2 Lab 2 — DNA Operations and Analysis

**Module:** `biotoolkit.lab2_ops`

Responsible for transcription, translation, mutation analysis, PCR, and digestion.

- `transcribe(dna)` — Converts DNA into RNA.
- `translate(mrna)` — Translates RNA into an amino-acid sequence.
- `classify(orig, mut)` — Classifies mutation effects.
- `pcr_copies(cycles, efficiency=1.0)` — Calculates PCR amplification.
- `cycles_needed(target, efficiency=1.0)` — Calculates the required PCR cycles.
- `digest(seq, site, cut_offset)` — Simulates restriction digestion and returns fragment strings.
- `copy_sequential(s, n)` — Performs sequential copying.
- `copy_doubling(s, n)` — Performs doubling copying.

### 3.3 Lab 3 — Partial Digest Problem: Brute Force

**Module:** `biotoolkit.lab3_pdp_brute`

Responsible for solving restriction mapping using brute-force search.

- `delta_multiset(X)` — Calculates pairwise distances while preserving multiplicity.
- `n_from_len(m)` — Determines the number of points from the distance count; returns `None` when the count is invalid.
- `brute_force_pdp(L)` — Finds valid point configurations.
- `mirror(X)` — Calculates the mirrored point configuration.

PDP distance multiplicities are represented using `collections.Counter`.

### 3.4 Lab 4 — Partial Digest Problem: Branch and Bound

**Module:** `biotoolkit.lab4_pdp_bb`

Responsible for restriction mapping using branch-and-bound techniques.

- `distances(y, X)` — Calculates distances from a candidate point.
- `place(L, X, w, sols, stats)` — Recursive placement helper.
- `partial_digest(L)` — Solves the partial digest problem.
- `spdp(gamma, lam)` — Implements the sequential partial digest problem.

`partial_digest(L)` returns:

```python
(solutions, stats)
```

The statistics dictionary contains:
- `calls`: Number of recursive calls.
- `tested`: Number of tested candidates.

### 3.5 Lab 5 — Motif Scoring

**Module:** `biotoolkit.lab5_motif_score`

Responsible for identifying and evaluating regulatory motifs.

- `validate_motifs(motifs)` — Validates motif collections.
- `profile(motifs)` — Builds a nucleotide profile.
- `consensus(motifs)` — Calculates the consensus sequence.
- `score(motifs)` — Calculates the motif score.
- `info_content(counts)` — Calculates information content.
- `consensus_score(dna, starts, l)` — Scores motifs at selected positions.
- `windows(sequence, l)` — Generates sequence windows.
- `greedy_motif_search(dna, l)` — Performs greedy motif search.
- `brute_force_motif(dna, l)` — Returns the best start vector and score as `(starts, score)`.

### 3.6 Lab 6 — Motif Search Algorithms

**Module:** `biotoolkit.lab6_motif_search`

Responsible for median string search and Hamming-distance calculations.

- `hamming(a, b)` — Calculates Hamming distance.
- `total_distance(w, dna)` — Calculates total minimum distance.
- `brute_force_median(dna, l)` — Finds the median string using brute force.
- `nearest_windows(v, dna)` — Finds the nearest window positions.
- `median_string_bb(dna, l)` — Finds the median string using branch and bound.

The branch-and-bound method returns:

```python
(best_pattern, best_distance, vertices_visited, leaves_examined)
```

### 3.7 Lab 7 — Genome Rearrangements

**Module:** `biotoolkit.lab7_rearrangements`

Responsible for permutation reversals and sorting algorithms.

- `validate_permutation(p)` — Validates a permutation.
- `reverse(p, i, j)` — Reverses a segment using 1-based inclusive endpoints.
- `simple_reversal_sort(p)` — Returns reversal steps, including each move and resulting permutation.
- `bfs_distances(n, prefix_only=False)` — Calculates reversal distances using BFS.
- `pancake_sort(p)` — Sorts a permutation using prefix reversals and returns the flip sequence.

## 4. Indexing Conventions

BioKit distinguishes between biological coordinates and Python sequence indices.

| Operation | Indexing convention |
|---|---|
| Restriction-site positions from `find_sites` | 1-based |
| Motif start positions from `nearest_windows` | 1-based |
| `consensus_score` start vector | 1-based |
| `reverse(p, i, j)` endpoints | 1-based inclusive |
| `most_gc_rich_window` start index | 0-based |
| Python string slicing | 0-based |

These conventions must remain consistent across all modules and interfaces.

## 5. Data Structures and Algorithm Rules

1. PDP distance collections preserve multiplicity using `collections.Counter`.
2. Brute-force PDP returns valid point configurations.
3. PDP solutions are sorted deterministically where formatted by the pipeline.
4. Branch-and-bound algorithms expose work statistics where specified.
5. Algorithm modules are separate from interface-specific input and output operations.
6. The pipeline is the single source of truth for integrated report generation.

## 6. Pipeline Contract

**Module:** `biotoolkit.pipeline`

Main function:

```python
run_pipeline(
    fasta_text,
    enzyme,
    cut_offset=1,
    motif_len=4,
    window=20,
    permutation=None,
    input_label="input.fasta"
)
```

The pipeline receives FASTA text and returns a complete report as a string.

It integrates six stages:

1. FASTA Summary.
2. Restriction Sites.
3. Digest Fragments.
4. Partial Digest Reconstruction.
5. Motif Analysis.
6. Genome Rearrangement Analysis.

Additional behavior:
- The pipeline reads the motif example data when the supplied FASTA does not contain at least two sequences.
- It uses the project permutation data for the rearrangement demonstration when no explicit permutation is supplied.
- The input label is for report display and must be a non-empty relative path.
- The report uses a fixed section order and deterministic formatting.

The pipeline is the single source of truth for report generation. Both the REPL and CLI call `run_pipeline()` and write its returned string to `report.txt`.

For identical inputs and options, both interfaces must produce byte-identical report content.

## 7. Interactive REPL

**Module:** `biotoolkit.repl`

The REPL provides an interactive interface for accessing the algorithms.

### 7.1 Existing commands

- `fasta`
- `translate`
- `digest`
- `pdp-brute`
- `pdp-bb`
- `motif-score`
- `greedy-motif`
- `brute-motif`
- `median-brute`
- `median-bb`
- `nearest-windows`
- `reverse`
- `reversal-sort`
- `bfs-distance`
- `pancake-sort`
- `report`

The REPL also accepts `exit` and `quit` to terminate the session.

### 7.2 Session commands

- `set name = expression` — Assigns an evaluated expression to a session variable.
- `name = expression` — Supports assignment without the `set` keyword.
- `ls` — Lists session variables.
- `help` — Displays built-in commands and registered functions.
- `help <name>` — Displays documentation and signature information for a registered function or command.

### 7.3 Direct function calls

The REPL exposes registered functions from the seven lab modules and the pipeline through an explicit function registry.

Supported expressions include:
- String, integer, and float literals.
- Session variables.
- Lists and tuples.
- Unary positive and negative numeric values.
- Calls to registered functions using positional arguments.

Only registered functions can be called. Keyword arguments, arbitrary attribute access, and unrestricted Python evaluation are not supported.

The REPL preserves the existing numbered command menu and delegates algorithm execution to the corresponding modules.

## 8. Command-Line Interface (CLI)

**Module:** `biotoolkit.cli`

The CLI uses `argparse` and provides the following subcommands:

| Subcommand | Purpose |
|---|---|
| `fasta` | Summarizes a FASTA file. |
| `translate` | Translates a DNA sequence. |
| `mutate` | Classifies a mutation using original and mutated sequences. |
| `digest` | Simulates restriction digestion. |
| `pdp-brute` | Solves PDP using brute force. |
| `pdp-bb` | Solves PDP using branch and bound. |
| `motif-score` | Calculates motif profile, consensus, and score. |
| `motif-search` | Runs motif search on a supplied file. |
| `reversals` | Sorts a permutation using reversals. |
| `pancake` | Sorts a permutation using pancake sorting. |
| `pipeline` | Runs the complete integrated analysis pipeline. |

The pipeline command accepts:

```powershell
toolkit pipeline --fasta data/example.fasta --enzyme GAATTC --cut-offset 1 --motif-len 4 --window 20
```

The CLI delegates algorithm execution to the lab modules and uses `run_pipeline()` for integrated report generation.

## 9. Edge Cases and Validation

The implementation includes validation and boundary handling in the relevant algorithm modules.

The test suite verifies, among other cases:

- Empty FASTA input.
- Empty enzyme input in the pipeline.
- Invalid PDP point counts.
- DNA operations and restriction-site handling.
- Motif scoring and search.
- Hamming-distance validation.
- Permutation operations.
- Pipeline report generation with different window settings.

Specific validation behavior should be read from the corresponding function implementation. This contract does not claim that every possible invalid input has been exhaustively tested.

## 10. Testing and Verification

The project uses Python's built-in `unittest` framework.

Test files:

- `tests/test_labs.py`
- `tests/test_pipeline.py`

Test execution:

```powershell
python -m unittest discover -s tests -v
```

**Verified result for the uploaded source snapshot:**

- Total tests: 33
- Passed: 33
- Failed: 0

The pipeline was also executed successfully through the REPL using:

```text
report data/example.fasta GAATTC
```

The report completed all six stages and was saved as `report.txt`.

The REPL and CLI report outputs were previously compared for identical inputs and produced matching content.

## 11. Packaging and Execution

The project uses a `src/` package layout.

Installation:

```powershell
python -m pip install -e .
```

Interactive REPL:

```powershell
biotoolkit
```

The package can also be launched as a module:

```powershell
python -m biotoolkit
```

CLI:

```powershell
toolkit --help
```

The two console entry points are defined in `pyproject.toml`:

```toml
[project.scripts]
biotoolkit = "biotoolkit.repl:main"
toolkit = "biotoolkit.cli:main"
```

The package configuration uses setuptools with the `src/` layout and declares:

```toml
dependencies = []
```

Therefore, the project has no third-party runtime dependencies.

## 12. Team Ownership

Complete the following table with the actual team members and reviewers.

| Component | Primary Owner | Secondary Reviewer |
|---|---|---|
| Lab 1 — DNA Operations | Khaled Elsafy | Ahmed Khaled |
| Lab 2 — DNA Operations | Ahmed Khaled | Mazen Hassan |
| Lab 3 — Brute Force PDP | Yousef Mansor | Khaled Elsafy |
| Lab 4 — Branch and Bound PDP | Mazen Hassan | Zeyad Mohamed |
| Lab 5 — Motif Scoring | Zeyad Mohamed | Ahmed Khaled |
| Lab 6 — Motif Search | Khaled Elsafy | Yousef Mansor |
| Lab 7 — Rearrangements | Ahmed Khaled | Zeyad Mohamed |
| REPL | Khaled Elsafy | Ahmed Khaled |
| CLI | Mazen Hassan | Khaled Elsafy |
| Pipeline | Yousef Mansor | Mazen Hassan |
| Tests and Packaging | Zeyad Mohamed | Khaled Elsafy |


**Note:** Ownership information must reflect the actual team assignments. Do not leave placeholders in the final submission.

---

## 13. Final Notes

This document describes the BioKit package structure, module responsibilities, public API behavior, indexing conventions, interfaces, pipeline, and recorded test results.

The contract must remain consistent with the submitted source code and must be updated whenever public function signatures or behavior change.