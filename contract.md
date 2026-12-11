# BioKit — API & Behavior Contract

**Course:** Bioinformatics Algorithms  
**Faculty:** Faculty of Science, Alexandria University  
**Semester:** Fall 2026–2027  
**Project:** BioKit — Integrated Bioinformatics Toolkit  
**Python:** 3.10+  
**Runtime dependencies:** Python Standard Library only  
**Submission Date:** December 15, 2026

---

## 1. Project Overview

BioKit is a Python package integrating seven bioinformatics algorithm topics into one toolkit.

The package provides:

- Seven algorithm modules.
- An interactive REPL.
- A command-line interface (CLI).
- A Tkinter desktop GUI.
- An integrated analysis pipeline.
- Automated regression tests using `unittest`.

The interfaces must delegate algorithm execution to the shared module functions. Algorithm logic must not be duplicated inside interface or presentation code.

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
│       ├── gui.py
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
└── report.txt
```

## 3. Module Responsibilities and Public APIs

The following descriptions summarize the public functions and their responsibilities. The submitted Python source files remain authoritative for exact signatures, defaults, validation, and return types.

### 3.1 DNA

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

### 3.2 DNA Processing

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

### 3.3 Brute Force PDP

**Module:** `biotoolkit.lab3_pdp_brute`

Responsible for solving restriction mapping using brute-force search.

- `delta_multiset(X)` — Calculates pairwise distances while preserving multiplicity.
- `n_from_len(m)` — Determines the number of points from the distance count; returns `None` when the count is invalid.
- `brute_force_pdp(L)` — Finds valid point configurations.
- `mirror(X)` — Calculates the mirrored point configuration.

PDP distance multiplicities are represented using `collections.Counter`, not `set`.

### 3.4 Branch & Bound PDP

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

`spdp(gamma, lam)` returns:

```python
(width, pairs, valid_maps)
```

### 3.5 Motif Scoring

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

### 3.6 Motif Search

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

### 3.7 Genome Rearrangements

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
7. The GUI must call the same underlying algorithm functions used by the other interfaces.
8. User-entered values in the GUI must be converted to the argument types expected by the selected algorithm.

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

The pipeline is the single source of truth for report generation. Interfaces that expose report generation must call `run_pipeline()` rather than implementing a second report generator.

For identical inputs and options, report content must be byte-identical.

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

The REPL exposes registered functions from the seven algorithm modules and the pipeline through an explicit function registry.

Supported expressions include:

- String, integer, and float literals.
- Session variables.
- Lists and tuples.
- Unary positive and negative numeric values.
- Calls to registered functions using positional arguments.

Only registered functions can be called. Keyword arguments, arbitrary attribute access, and unrestricted Python evaluation are not supported.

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

Example:

```powershell
toolkit pipeline --fasta data/example.fasta --enzyme GAATTC --cut-offset 1 --motif-len 4 --window 20
```

The CLI delegates algorithm execution to the lab modules and uses `run_pipeline()` for integrated report generation.

## 9. Tkinter Desktop GUI

**Module:** `biotoolkit.gui`

The desktop interface is implemented using `tkinter` and `tkinter.ttk`, both from the Python Standard Library.

### 9.1 Launching

From the repository root:

```powershell
python -m biotoolkit.gui
```

After installation, the registered entry point is:

```powershell
biokit-gui
```

### 9.2 Interface organization

The GUI provides:

- **Dashboard:** displays the number of algorithm categories and operations, and provides navigation to each category.
- **Algorithm workspace:** presents a selector for the chosen operation, dynamically generated input fields, and execution controls.
- **Results panel:** displays returned values and errors, and provides copy and clear actions.
- **Analysis Pipeline:** accepts a FASTA file and pipeline parameters, displays the generated report, and exports it as a text file.

### 9.3 Algorithm categories shown in the GUI

The GUI uses these display names:

1. `1 - DNA`
2. `2 - DNA Processing`
3. `3 - Brute Force PDP`
4. `4 - Branch & Bound PDP`
5. `5 - Motif Scoring`
6. `6 - Motif Search`
7. `7 - Genome Rearrangements`

The display labels do not change the underlying Python module names or public function names.

### 9.4 Operation coverage

The GUI exposes 40 operations across the seven categories:

| Category | Number of operations |
|---|---:|
| DNA | 9 |
| DNA Processing | 8 |
| Brute Force PDP | 4 |
| Branch & Bound PDP | 2 |
| Motif Scoring | 7 |
| Motif Search | 5 |
| Genome Rearrangements | 5 |
| **Total** | **40** |

### 9.5 Input handling

Each operation defines its own input fields. The GUI converts entered values into the expected types:

- `int` — integer input.
- `float` — floating-point input.
- `bool` — Boolean input.
- `ints` — comma-separated or newline-separated integers.
- `strings` — newline-separated strings, with comma separators also accepted.
- `text` — single-line text.
- `multiline` — multi-line text.

The GUI invokes the selected function with the converted positional arguments. It displays returned values in the results panel and catches exceptions for display as error messages.

### 9.6 Pipeline behavior

The GUI reads the selected FASTA file as UTF-8 text and calls the shared `run_pipeline()` function with the configured enzyme, cut offset, motif length, window size, and input filename.

The generated report can be previewed in the GUI and exported to a user-selected `.txt` file.

### 9.7 GUI constraints

- No algorithm implementation is duplicated in the GUI.
- The GUI must use the shared functions from the algorithm modules and pipeline.
- GUI code must remain within the Python Standard Library.
- The GUI is an additional interface; it must not change REPL or CLI behavior.

## 10. Edge Cases and Validation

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

## 11. Testing and Verification

The project uses Python's built-in `unittest` framework.

Test files:

- `tests/test_labs.py`
- `tests/test_pipeline.py`

Run the tests from the repository root:

```powershell
python -m unittest discover -s tests -v
```

**Previously verified result for the project source snapshot:**

- Total tests: 33
- Passed: 33
- Failed: 0

The pipeline was also executed through the REPL and CLI. Their report outputs were compared for identical inputs and produced matching content in the previously verified snapshot.

The GUI should additionally be smoke-tested by launching it, opening each category, running representative operations, and generating and exporting a pipeline report. The 33-test result above refers to the automated test suite and does not claim automated GUI test coverage.

## 12. Packaging and Execution

The project uses a `src/` package layout and setuptools as its build backend.

Install in editable mode:

```powershell
python -m pip install -e .
```

Interactive REPL:

```powershell
biotoolkit
```

Module launch:

```powershell
python -m biotoolkit
```

CLI:

```powershell
toolkit --help
```

GUI:

```powershell
biokit-gui
```

The console entry points are defined in `pyproject.toml`:

```toml
[project.scripts]
biotoolkit = "biotoolkit.repl:main"
toolkit = "biotoolkit.cli:main"
biokit-gui = "biotoolkit.gui:main"
```

The package declares:

```toml
dependencies = []
```

Therefore, the project has no third-party runtime dependencies.

## 13. Team Ownership

| Component | Primary Owner | Secondary Reviewer |
|---|---|---|
| DNA | Khaled Elsafy | Ahmed Khaled |
| DNA Processing | Ahmed Khaled | Mazen Hassan |
| Brute Force PDP | Yousef Mansor | Khaled Elsafy |
| Branch & Bound PDP | Mazen Hassan | Zeyad Mohamed |
| Motif Scoring | Zeyad Mohamed | Ahmed Khaled |
| Motif Search | Khaled Elsafy | Yousef Mansor |
| Genome Rearrangements | Ahmed Khaled | Zeyad Mohamed |
| REPL | Khaled Elsafy | Ahmed Khaled |
| CLI | Mazen Hassan | Khaled Elsafy |
| Pipeline | Yousef Mansor | Mazen Hassan |
| Tests and Packaging | Zeyad Mohamed | Khaled Elsafy |
| Tkinter GUI | Khaled Elsafy | Ahmed Khaled |

## 14. Final Notes

This document describes the BioKit package structure, module responsibilities, public API behavior, indexing conventions, interfaces, pipeline, and recorded test results.

The contract must remain consistent with the submitted source code and must be updated whenever public function signatures, behavior, interface responsibilities, or component ownership change.
