# Getting Started

**M.Sc. Medical Bioinformatics — Project Setup Guide**

This guide helps you set up your environment and run the projects in this folder.

> **Windows user?** Every step below shows both Windows and Linux/Mac commands side by side. Follow the Windows column.

---

## Step 1: Install Python

Check if Python is already installed by opening your terminal and running:

| Windows (Command Prompt / PowerShell) | Linux / Mac (Terminal) |
|---------------------------------------|------------------------|
| `python --version` | `python3 --version` |

If not installed, download from: **https://www.python.org/downloads/**
- Install Python 3.10 or higher
- **Windows:** during installation, check **"Add Python to PATH"** — this is important, do not skip it
- **Linux/Mac:** Python 3 is usually pre-installed; if not, use your package manager (`sudo apt install python3`)

### How to add Python to PATH on Windows (if you missed it during install)

**Option A — Easiest:** Uninstall Python (Windows Settings → Apps → find Python → Uninstall), then reinstall from python.org and this time tick **"Add Python to PATH"** on the first screen of the installer.

**Option B — Manual (without reinstalling):**
1. Press `Win + S`, search **"Edit the system environment variables"**, open it
2. Click **"Environment Variables"** button at the bottom
3. Under **"User variables"**, select **"Path"** → click **"Edit"**
4. Click **"New"** and add these two paths (replace `Python312` with your version, e.g. `Python311`):
   ```
   C:\Users\YourName\AppData\Local\Programs\Python\Python312\
   C:\Users\YourName\AppData\Local\Programs\Python\Python312\Scripts\
   ```
5. Click OK on all dialogs → close and reopen Command Prompt
6. Run `python --version` to confirm it works

> **Tip — find your Python install path:** In Command Prompt, type `where python`. If it shows a path, Python is already in PATH and you are done. If it says "not found", use Option A above.

---

## Step 2: Choose a Code Editor

**VS Code** is recommended (free, works on Windows, Linux, and Mac):
1. Download from https://code.visualstudio.com/
2. Install the **Python extension** (search "Python" in the Extensions panel on the left)
3. Open the `projects/` folder in VS Code: File → Open Folder

**Alternatives:** PyCharm Community Edition, Jupyter Notebook (both work on Windows)

---

## Step 3: Open a Terminal

- **Windows:** Press `Win + R`, type `cmd`, press Enter — or use the built-in terminal in VS Code (`Ctrl + ~`)
- **Linux/Mac:** Open Terminal from Applications, or use the built-in terminal in VS Code

---

## Step 4: Run a Python Script

### From the terminal:

| Windows | Linux / Mac |
|---------|-------------|
| `cd semester-2\python-practice\section1_dna_rna_basics` | `cd semester-2/python-practice/section1_dna_rna_basics` |
| `python 01_count_nucleotides.py` | `python3 01_count_nucleotides.py` |

> **Note:** Windows uses backslash `\` in paths and the command `python`. Linux/Mac use forward slash `/` and `python3`.

### From VS Code (easiest — same on all platforms):
1. Open any `.py` file
2. Click the **▷ Run** button (top right corner) or press `Ctrl+F5`

---

## Step 5: Run a Portfolio Project

Each numbered project (01–10) has a `src/` folder with the main script:

**Windows:**
```
cd semester-2\01_rna_seq_analysis
python src\analysis.py
```

**Linux / Mac:**
```
cd semester-2/01_rna_seq_analysis
python3 src/analysis.py
```

Output files (reports, results) are saved in the `output/` folder of each project. Pre-run sample outputs are already included so you can see what the expected results look like.

---

## Step 6: Install Flask (only for Project 10)

Project 10 (Web Dashboard) is the only project that needs an external library. Install it once:

| Windows | Linux / Mac |
|---------|-------------|
| `pip install flask` | `pip3 install flask` |

Run the web app:

**Windows:**
```
cd semester-2\10_bioinfo_web_dashboard
python src\app.py
```

**Linux / Mac:**
```
cd semester-2/10_bioinfo_web_dashboard
python3 src/app.py
```

Then open your browser at: **http://127.0.0.1:5000**

---

## Folder Structure

```
projects/
├── GETTING_STARTED.md         ← You are here
├── ROADMAP.md                 ← What to study and in what order
├── README.md                  ← Full project overview
│
├── semester-1/                ← R and C projects (Sem 1)
│   ├── 01_gene_expression_analysis/
│   ├── 02_enzyme_kinetics_analysis/
│   ├── 03_dna_sequence_analyzer/
│   └── 04_protein_amino_acid_analyzer/
│
└── semester-2/                ← Python projects (Sem 2)
    ├── 01_rna_seq_analysis/
    ├── 02_genome_annotation_parser/
    ├── 03_dna_sequencing_quality/
    ├── 04_protein_structure_analyzer/
    ├── 05_mass_spec_analysis/
    ├── 06_pairwise_sequence_alignment/
    ├── 07_blast_result_parser/
    ├── 08_phylogenetic_tree_builder/
    ├── 09_gene_database/
    ├── 10_bioinfo_web_dashboard/
    └── python-practice/       ← 120 practice problems
        ├── PYTHON_REFERENCE.md ← Python cheatsheet for bioinformatics
        └── section1_dna_rna_basics/ ... section8_bonus/
```

Each portfolio project follows this structure:
```
01_rna_seq_analysis/
├── README.md     ← Problem description, concepts, how to run
├── src/          ← Python code
├── data/         ← Input data files
└── output/       ← Pre-run sample results (your results will go here too)
```

---

## Common Errors and Fixes

| Error | Meaning | Fix |
|-------|---------|-----|
| `python3: command not found` (Linux/Mac) | Python not installed | Install Python 3 from python.org |
| `'python' is not recognized` (Windows) | Python not in PATH | Reinstall Python and check "Add Python to PATH" |
| `ModuleNotFoundError: flask` | Flask not installed | Run `pip install flask` (Windows) or `pip3 install flask` (Linux/Mac) |
| `FileNotFoundError` | Wrong folder | Make sure you `cd` to the correct directory first |
| `IndentationError` | Spaces/tabs mixed | Use 4 spaces consistently (VS Code does this automatically) |
| `SyntaxError` | Typo in code | Check the line number shown in the error message |

---

## Where to Start

If you are new to Python or just starting Semester 2:

1. **First** — Read `semester-2/python-practice/PYTHON_REFERENCE.md` for a quick Python refresher
2. **Then** — Work through `python-practice/section1_dna_rna_basics/` (problems 1–20)
3. **Then** — Open the portfolio projects in order (01 → 10)
4. **Roadmap** — See `ROADMAP.md` for a week-by-week plan

---

## Need Help?

- Python docs: https://docs.python.org/3/
- Biopython docs: https://biopython.org/wiki/Documentation
- Stack Overflow: https://stackoverflow.com/questions/tagged/python+bioinformatics
