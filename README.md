 <div align="center">

# 🧬 BioKit

### Integrated Bioinformatics Algorithms Toolkit

**Explore sequences. Analyze motifs. Reconstruct maps. Study genome rearrangements.**

A Python-based bioinformatics toolkit that brings seven algorithmic topics together through reusable modules, an interactive REPL, a command-line interface, an integrated analysis pipeline, and a desktop GUI.

[![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![Standard Library](https://img.shields.io/badge/Runtime-Standard%20Library-2563EB)](https://docs.python.org/3/library/)
[![Tests](https://img.shields.io/badge/Tests-unittest-16A34A)](https://docs.python.org/3/library/unittest.html)

</div>

---
 &#x20;\<p align="center">   \<a href="#overview">\<img src="[https://img.shields.io/badge/Overview-2563EB?style=for-the-badge](https://img.shields.io/badge/Overview-2563EB?style=for-the-badge)" alt="Overview">\</a>   \<a href="#features">\<img src="[https://img.shields.io/badge/Features-7C3AED?style=for-the-badge](https://img.shields.io/badge/Features-7C3AED?style=for-the-badge)" alt="Features">\</a>   \<a href="#algorithm-categories">\<img src="[https://img.shields.io/badge/Algorithms-0891B2?style=for-the-badge](https://img.shields.io/badge/Algorithms-0891B2?style=for-the-badge)" alt="Algorithms">\</a>   \<a href="#desktop-application">\<img src="[https://img.shields.io/badge/Desktop_App-0D9488?style=for-the-badge](https://img.shields.io/badge/Desktop_App-0D9488?style=for-the-badge)" alt="Desktop App">\</a>   \<a href="#installation">\<img src="[https://img.shields.io/badge/Installation-D97706?style=for-the-badge](https://img.shields.io/badge/Installation-D97706?style=for-the-badge)" alt="Installation">\</a>   \<a href="#usage">\<img src="[https://img.shields.io/badge/Usage-DB2777?style=for-the-badge](https://img.shields.io/badge/Usage-DB2777?style=for-the-badge)" alt="Usage">\</a>   \<a href="#project-structure">\<img src="[https://img.shields.io/badge/Structure-475569?style=for-the-badge](https://img.shields.io/badge/Structure-475569?style=for-the-badge)" alt="Structure">\</a>   \<a href="#team">\<img src="[https://img.shields.io/badge/Team-4F46E5?style=for-the-badge](https://img.shields.io/badge/Team-4F46E5?style=for-the-badge)" alt="Team">\</a> \</p>

## Overview

BioKit is an integrated toolkit developed for the **Bioinformatics Algorithms** course at the Faculty of Science, Alexandria University.

The project organizes algorithms from seven course topics into one installable Python package. Users can execute individual algorithms, explore functions interactively, run command-line operations, or generate a complete multi-stage bioinformatics report.

The desktop application provides a graphical way to access the same algorithm functions without duplicating their implementation.

## Features

- **Seven algorithm categories** covering DNA operations, DNA processing, partial digest problems, motif analysis, and genome rearrangements.
- **40 algorithm operations** exposed through the desktop interface.
- **Interactive REPL** for direct function calls and session-based work.
- **Command-Line Interface (CLI)** with dedicated subcommands.
- **Integrated analysis pipeline** that generates a structured report from FASTA input.
- **Tkinter desktop GUI** with a dashboard, category navigation, algorithm input forms, result panels, and pipeline report export.
- **Automated tests** using Python's built-in `unittest` framework.
- **No third-party runtime dependencies.**

## Algorithm Categories

| Category | Main Topics |
|---|---|
| **1 - DNA** | Complement, reverse complement, GC content, hydrogen bonds, restriction sites, FASTA parsing |
| **2 - DNA Processing** | Transcription, translation, mutation classification, PCR, restriction digestion |
| **3 - Brute Force PDP** | Pairwise distance multisets, point reconstruction, mirror configurations |
| **4 - Branch & Bound PDP** | Partial digest and simplified partial digest algorithms |
| **5 - Motif Scoring** | Profile matrices, consensus sequences, motif scores, information content, greedy and brute-force search |
| **6 - Motif Search** | Hamming distance, total distance, median strings, nearest windows, branch-and-bound search |
| **7 - Genome Rearrangements** | Permutation validation, segment reversal, reversal sorting, BFS reversal distances, pancake sorting |

## Desktop Application

BioKit includes a desktop interface built with **Tkinter**, using only Python's standard library.

The GUI includes:

- **Dashboard:** overview of the available algorithm categories and operation count.
- **Algorithm navigation:** direct access to the seven named categories.
- **Algorithm workspace:** dynamically generated inputs based on the selected operation.
- **Execution results:** dedicated output panel with copy and clear actions.
- **Analysis Pipeline:** FASTA file selection, pipeline parameter configuration, report preview, and report export.

### Launch the GUI

```bash
python -m biotoolkit.gui
```

If the package is installed, the GUI can also be launched using:

```bash
biokit-gui
```

### Download BioKit for Windows

<blockquote>

**Ready-to-use Windows Desktop Application**

Download the pre-built BioKit application without installing Python or setting up the development environment.

[**⬇️ Download BioKit v1.0.0 — Windows**](https://github.com/Khaledelsafy123/BioKit/releases/tag/v1.0.0)

</blockquote>

#### Installation

1. Open the [BioKit v1.0.0 Release](https://github.com/Khaledelsafy123/BioKit/releases/tag/v1.0.0).
2. Download `BioKit-Windows.zip` from the release assets.
3. Extract the ZIP archive.
4. Open the extracted `BioKit` folder.
5. Double-click `BioKit.exe` to launch the application.

**Note:** The Windows release includes the required application files. Keep the extracted folder structure intact when running the application.

## Integrated Analysis Pipeline

The pipeline combines the toolkit's algorithms into a single report containing six stages:

1. FASTA Summary
2. Restriction Sites
3. Digest Fragments
4. Partial Digest Reconstruction
5. Motif Analysis
6. Genome Rearrangement Analysis

The pipeline is implemented once in `biotoolkit.pipeline` and reused by the interfaces that expose report generation.

### Run the pipeline using the CLI

```bash
toolkit pipeline --fasta data/example.fasta --enzyme GAATTC --cut-offset 1 --motif-len 4 --window 20
```

The pipeline accepts FASTA text and analysis parameters, then returns the report as a string. The CLI is responsible for writing the generated report to a file.

## Installation

### Requirements

- Python 3.10 or later
- `pip`
- No third-party runtime packages

### Clone the repository

```bash
git clone https://github.com/Khaledelsafy123/BioKit.git
cd BioKit
```

### Create and activate a virtual environment (recommended)

**Windows PowerShell**

```powershell
python -m venv .venv
.venv\Scripts\Activate.ps1
```

**macOS / Linux**

```bash
python3 -m venv .venv
source .venv/bin/activate
```

### Install in editable mode

```bash
python -m pip install -e .
```

Editable installation registers the following commands:

- `biotoolkit` — interactive REPL
- `toolkit` — command-line interface
- `biokit-gui` — desktop application

## Usage

### 1. Interactive REPL

```bash
biotoolkit
```

You can also launch it directly as a module:

```bash
python -m biotoolkit
```

The REPL provides built-in commands, session variables, help, and registered algorithm function calls.

### 2. Command-Line Interface

Display available commands:

```bash
toolkit --help
```

Run a specific command using its subcommand and options. For example:

```bash
toolkit pipeline --fasta data/example.fasta --enzyme GAATTC
```

### 3. Desktop GUI

```bash
python -m biotoolkit.gui
```

Or, after editable installation:

```bash
biokit-gui
```

### 4. Run the tests

From the repository root:

```bash
python -m unittest discover -s tests -v
```

## Project Structure

```text
BioKit/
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
├── README.md
├── contract.md
├── pyproject.toml
└── report.txt
```

## Architecture

BioKit separates algorithm implementation from its user interfaces:

- **Algorithm modules** contain the reusable bioinformatics functions.
- **REPL** provides an interactive command environment.
- **CLI** provides terminal-based subcommands.
- **GUI** provides a Tkinter desktop interface.
- **Pipeline** coordinates algorithms to generate the integrated report.
- **Tests** verify algorithm behavior and pipeline integration.

All interfaces delegate to the shared algorithm modules. The GUI does not implement separate copies of the algorithms.

## Technical Constraints

- Python 3.10+
- Python Standard Library only at runtime
- `dependencies = []` in `pyproject.toml`
- Tkinter for the desktop interface
- `unittest` for automated testing
- `src/` package layout
- Deterministic pipeline report generation

## Testing

The project uses Python's built-in `unittest` framework.

```bash
python -m unittest discover -s tests -v
```

The previously verified project snapshot completed **33 tests successfully**. Run the command above on the current checkout to verify its present state.

## Team

Developed as a team project for the Bioinformatics Algorithms course.

| Component | Primary Owner | Secondary Reviewer |
|---|---|---|
| 1. DNA | Khaled Elsafy | Ahmed Khaled |
| 2. DNA Processing | Ahmed Khaled | Mazen Hassan |
| 3. Brute Force PDP | Yousef Mansor | Khaled Elsafy |
| 4. Branch & Bound PDP | Mazen Hassan | Zeyad Mohamed |
| 5. Motif Scoring | Zeyad Mohamed | Ahmed Khaled |
| 6. Motif Search | Khaled Elsafy | Yousef Mansor |
| 7. Genome Rearrangements | Ahmed Khaled | Zeyad Mohamed |
| REPL | Khaled Elsafy | Ahmed Khaled |
| CLI | Mazen Hassan | Khaled Elsafy |
| Pipeline | Yousef Mansor | Mazen Hassan |
| Tests and Packaging | Zeyad Mohamed | Khaled Elsafy |

---

## 👥 Team Members

| Name | GitHub |
|---|---|
| Khaled Elsafy | [@khaledelsafy123](https://github.com/khaledelsafy123) |
| Mazen Hassan | [@MazenHassan-10](https://github.com/MazenHassan-10) |
| Ahmed Khaled | [@ahmeddwieb1](https://github.com/ahmeddwieb1) |
| Zeyad Mohamed | [@Ziad-004](https://github.com/Ziad-004) |
| Yousef Mansor | [@yousefalhwety](https://github.com/yousefalhwety) |

<div align="center">

**BioKit — Bringing bioinformatics algorithms into one toolkit.**

</div>
