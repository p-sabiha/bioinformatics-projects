# Bioinformatics Projects

**M.Sc. Medical Bioinformatics** | Sri Ramachandra Institute of Higher Education and Research, Chennai

A collection of bioinformatics projects demonstrating computational biology skills, statistical analysis, and programming.

---

## Semester 1 Projects

| # | Project | Language | Domain | Description |
|---|---------|----------|--------|-------------|
| 1 | [Gene Expression Analysis](semester-1/01_gene_expression_analysis) | R | Cell Biology | Statistical analysis of gene expression data, t-tests, volcano plots |
| 2 | [Enzyme Kinetics Analysis](semester-1/02_enzyme_kinetics_analysis) | R | Biochemistry | Michaelis-Menten kinetics, Km/Vmax calculation, curve fitting |
| 3 | [DNA Sequence Analyzer](semester-1/03_dna_sequence_analyzer) | C | Molecular Biology | FASTA parser, nucleotide counting, GC content analysis |
| 4 | [Protein Composition Analyzer](semester-1/04_protein_amino_acid_analyzer) | C | Biochemistry | Amino acid frequency, molecular weight, hydrophobicity analysis |

---

## Semester 2 Projects

| # | Project | Language | Domain | Description |
|---|---------|----------|--------|-------------|
| 1 | [RNA-Seq Differential Expression](semester-2/01_rna_seq_analysis) | Python | Genomics & Transcriptomics | Gene expression analysis, DEG identification, volcano plots |
| 2 | [Genome Annotation Parser](semester-2/02_genome_annotation_parser) | Python | Genomics & Transcriptomics | GFF3/GTF parsing, gene feature extraction, genome statistics |
| 3 | [DNA Sequencing Quality Analysis](semester-2/03_dna_sequencing_quality) | Python | Genomics & Transcriptomics | FASTQ parsing, Phred quality scores, read filtering |
| 4 | [Protein Structure Analyzer](semester-2/04_protein_structure_analyzer) | Python | Biophysics & Proteomics | PDB file parsing, structure analysis, Ramachandran angles |
| 5 | [Mass Spectrometry Analysis](semester-2/05_mass_spec_analysis) | Python | Biophysics & Proteomics | Peptide mass fingerprinting, m/z peak analysis |
| 6 | [Pairwise Sequence Alignment](semester-2/06_pairwise_sequence_alignment) | Python | Sequence Analysis | Needleman-Wunsch & Smith-Waterman algorithms |
| 7 | [BLAST Result Parser](semester-2/07_blast_result_parser) | Python | Sequence Analysis | BLAST output parsing, hit filtering, alignment extraction |
| 8 | [Phylogenetic Tree Builder](semester-2/08_phylogenetic_tree_builder) | Python | Sequence Analysis | Distance matrix, neighbor-joining tree construction |
| 9 | [Gene Database](semester-2/09_gene_database) | Python + SQL | DBMS & Web Technology | SQLite gene/protein database with Python CRUD interface |
| 10 | [Bioinformatics Web Dashboard](semester-2/10_bioinfo_web_dashboard) | Python + Flask | DBMS & Web Technology | Web app for sequence analysis tools |

### Python Practice Problems

> **Note:** The 10 portfolio projects above are full applications — each has real data files, hundreds of lines of code, complete algorithms, and generated output. The 120 problems below are short single-concept exercises (20–50 lines each) meant for drilling Python and bioinformatics fundamentals. Think of the projects as essays and the practice problems as grammar exercises.

120 bioinformatics problems in Python, organized by topic:

| Section | Topic | Problems |
|---------|-------|----------|
| [Section 1](semester-2/python-practice/section1_dna_rna_basics/) | DNA/RNA/Protein Basics | 1–20 |
| [Section 2](semester-2/python-practice/section2_sequence_alignment/) | Sequence Alignment & Comparison | 21–35 |
| [Section 3](semester-2/python-practice/section3_mutations_variants/) | Mutations & Variants | 36–55 |
| [Section 4](semester-2/python-practice/section4_file_handling/) | File Handling (FASTA/FASTQ/GFF) | 56–70 |
| [Section 5](semester-2/python-practice/section5_gene_expression/) | Gene Expression & RNA-Seq | 71–85 |
| [Section 6](semester-2/python-practice/section6_data_structures/) | Data Structures & Algorithms | 86–95 |
| [Section 7](semester-2/python-practice/section7_real_world/) | Real-World / Interview-Level | 96–100 |
| [Section 8](semester-2/python-practice/section8_bonus/) | Bonus: Advanced Problems | 101–120 |

---

## Learning Strategy

### Why Python for Semester 2?

Semester 2 is the **core bioinformatics semester** — all 10 projects are Python-based. Here's why:

- **Python is the language of bioinformatics.** Biopython, pandas, and the entire bioinformatics ecosystem runs on Python.
- **Every future course uses Python** — Semester 3 (AI/ML, Drug Design, Big Data) and Semester 4 (Dissertation) all require Python proficiency.
- **DBMS & Web Technology is only 2 credits and CIA-only** (no end-semester exam). SQL concepts are covered through Python's built-in SQLite module. No need to learn PHP separately.
- **The Course Analysis says it best:** *"Python is the thread that connects everything."*

### Language Progression

| Semester | Languages | Why |
|----------|-----------|-----|
| Semester 1 | R + C | Foundations: statistics (R) and programming logic (C) |
| Semester 2 | **Python** | Core bioinformatics: sequences, genomics, proteomics, databases |
| Semester 3 | Python | Advanced: AI/ML, drug design, big data |
| Semester 4 | Python | Dissertation research |

---

## Skills Demonstrated

### Programming
![Python](https://img.shields.io/badge/-Python-3776AB?style=flat&logo=python&logoColor=white)
![R](https://img.shields.io/badge/-R-276DC3?style=flat&logo=r&logoColor=white)
![C](https://img.shields.io/badge/-C-A8B9CC?style=flat&logo=c&logoColor=black)
![SQL](https://img.shields.io/badge/-SQL-4479A1?style=flat&logo=sqlite&logoColor=white)
![Flask](https://img.shields.io/badge/-Flask-000000?style=flat&logo=flask&logoColor=white)

### Bioinformatics
- Sequence analysis (DNA, RNA, Protein)
- Sequence alignment (Needleman-Wunsch, Smith-Waterman, BLAST)
- Variant calling and mutation analysis
- Gene expression & RNA-Seq analysis
- Phylogenetic analysis
- File format parsing (FASTA, FASTQ, GFF, VCF, PDB)
- Statistical analysis of biological data
- Data visualization

### Concepts
- Cell and Molecular Biology
- Biochemistry (Enzyme kinetics, Protein chemistry)
- Genomics & Transcriptomics
- Biophysics & Proteomics
- Biostatistics
- Database design & web applications

---

## How to Run

> See `GETTING_STARTED.md` for full setup instructions. Quick reference below.

### Python Projects (Semester 2)

| Windows | Linux / Mac |
|---------|-------------|
| `cd semester-2\01_rna_seq_analysis` | `cd semester-2/01_rna_seq_analysis` |
| `python src\analysis.py` | `python3 src/analysis.py` |

### Python Practice Problems

| Windows | Linux / Mac |
|---------|-------------|
| `cd semester-2\python-practice\section1_dna_rna_basics` | `cd semester-2/python-practice/section1_dna_rna_basics` |
| `python 01_count_nucleotides.py` | `python3 01_count_nucleotides.py` |

### R Projects (Semester 1)
```bash
cd semester-1/01_gene_expression_analysis/src
Rscript analysis.R
```

### C Projects (Semester 1)
```bash
cd semester-1/03_dna_sequence_analyzer/src
gcc -o dna_analyzer dna_analyzer.c
./dna_analyzer ../data/sample1.fasta
```

---

## Repository Structure

```
projects/
├── GETTING_STARTED.md                     ← Start here: setup + how to run
├── ROADMAP.md                             ← 16-week study plan + priority guide
├── README.md                              ← This file
│
├── semester-1/                            ← R + C projects
│   ├── 01_gene_expression_analysis/
│   │   ├── README.md                      ← Problem description + how to run
│   │   ├── src/                           ← Source code (R scripts)
│   │   ├── data/                          ← Input data files
│   │   └── output/                        ← Results go here
│   ├── 02_enzyme_kinetics_analysis/
│   ├── 03_dna_sequence_analyzer/
│   └── 04_protein_amino_acid_analyzer/
│
└── semester-2/                            ← Python projects (run with python3 src/<script>.py)
    ├── 01_rna_seq_analysis/
    │   ├── README.md                      ← explains the project and how to run
    │   ├── src/analysis.py                ← main script: DEG analysis + volcano data
    │   ├── data/expression_data.csv       ← gene expression counts (30 genes × 6 samples)
    │   ├── data/sample_info.csv           ← which samples are control vs treatment
    │   └── output/de_results.csv          ← differentially expressed genes with p-values
    │           volcano_data.csv           ← fold change + significance for each gene
    │           summary_report.txt         ← plain-text summary of findings
    ├── 02_genome_annotation_parser/
    │   ├── README.md                      ← explains GFF3 format and how to run
    │   ├── src/parser.py                  ← main script: parses GFF3, builds gene models
    │   ├── data/sample_annotation.gff3    ← genome annotation file (20 genes)
    │   └── output/annotation_report.txt   ← gene feature stats and summary
    │           gene_summary.csv           ← per-gene: length, exon count, strand
    ├── 03_dna_sequencing_quality/
    │   ├── README.md                      ← explains FASTQ format and Phred scores
    │   ├── src/quality_analysis.py        ← main script: parses FASTQ, filters reads
    │   ├── data/sample_reads.fastq        ← 50 raw sequencing reads with quality scores
    │   └── output/per_position_quality.csv ← mean quality at each base position (1–106)
    │           per_read_stats.csv         ← per-read: length, mean Q, GC%, pass/fail
    │           filtered_reads.fastq       ← 45 reads that passed quality filter
    │           quality_report.txt         ← full quality analysis summary
    ├── 04_protein_structure_analyzer/
    │   ├── README.md                      ← explains PDB format and dihedral angles
    │   ├── src/structure_analyzer.py      ← main script: parses PDB, computes angles
    │   ├── data/sample_protein.pdb        ← 50-residue synthetic protein (200 atoms)
    │   └── output/structure_report.txt    ← residue composition, phi/psi, sec. structure
    ├── 05_mass_spec_analysis/
    │   ├── README.md                      ← explains mass spec and peptide fingerprinting
    │   ├── src/mass_spec.py               ← main script: tryptic digest + peak matching
    │   ├── data/protein_sequence.txt      ← input protein (BSA fragment, 251 aa)
    │   ├── data/spectrum.csv              ← experimental m/z peaks and intensities
    │   └── output/mass_spec_report.txt    ← matched peptides, coverage map, digest table
    ├── 06_pairwise_sequence_alignment/
    │   ├── README.md                      ← explains NW (global) and SW (local) algorithms
    │   ├── src/alignment.py               ← main script: implements both algorithms
    │   ├── data/sequences.fasta           ← 6 sequences (hemoglobin, insulin, short demo)
    │   └── output/alignment_report.txt    ← full alignments with scoring matrices
    ├── 07_blast_result_parser/
    │   ├── README.md                      ← explains BLAST output format (outfmt 6)
    │   ├── src/blast_parser.py            ← main script: parses TSV, filters, summarises
    │   ├── data/blast_results.tsv         ← 51 BLAST hits for 8 query sequences
    │   └── output/blast_report.txt        ← best hits per query, identity distribution
    ├── 08_phylogenetic_tree_builder/
    │   ├── README.md                      ← explains UPGMA vs Neighbor-Joining
    │   ├── src/phylo_builder.py           ← main script: distance matrix + two tree methods
    │   ├── data/sequences.fasta           ← 8 hemoglobin sequences across species
    │   └── output/phylo_report.txt        ← distance matrix, ASCII trees, tree comparison
    ├── 09_gene_database/
    │   ├── README.md                      ← explains SQLite schema and CRUD operations
    │   ├── src/gene_db.py                 ← main script: database + interactive menu
    │   ├── data/genes.csv                 ← 20 genes across 4 organisms
    │   ├── data/proteins.csv              ← 18 proteins with sequence length and MW
    │   ├── data/expression.csv            ← 50 expression records (TPM, tissue, condition)
    │   └── output/gene_database.db        ← SQLite database file (open with DB Browser)
    │           summary_report.txt         ← top expressed genes, cancer vs normal table
    ├── 10_bioinfo_web_dashboard/
    │   ├── README.md
    │   ├── src/app.py                     ← Flask app (run: python3 src/app.py)
    │   └── src/templates/                 ← HTML templates (index + result pages)
    └── python-practice/
        ├── PYTHON_REFERENCE.md            ← Python cheatsheet: strings, dicts, file I/O, etc.
        ├── README.md                      ← overview of all 120 problems by section
        ├── bioinformatics_problems_reference.pdf ← original problem set PDF
        ├── section1_dna_rna_basics/       ← problems 1–20: DNA/RNA/protein fundamentals
        ├── section2_sequence_alignment/   ← problems 21–35: Hamming, edit distance, NW, SW
        ├── section3_mutations_variants/   ← problems 36–55: SNPs, InDels, VCF parsing
        ├── section4_file_handling/        ← problems 56–70: FASTA, FASTQ, GFF parsing
        ├── section5_gene_expression/      ← problems 71–85: expression matrix, fold change
        ├── section6_data_structures/      ← problems 86–95: hash maps, sliding window
        ├── section7_real_world/           ← problems 96–100: end-to-end mini pipelines
        └── section8_bonus/               ← problems 101–120: CpG islands, k-mers, TPM
```

---

## About

These projects are part of my M.Sc. Medical Bioinformatics curriculum at Sri Ramachandra Institute. Each project applies programming skills to solve biological problems.

---

## Connect

[![LinkedIn](https://img.shields.io/badge/-LinkedIn-0A66C2?style=flat&logo=linkedin&logoColor=white)](https://linkedin.com/in/sabiha-patan)
[![Email](https://img.shields.io/badge/-Email-EA4335?style=flat&logo=gmail&logoColor=white)](mailto:ps.patansabiha@gmail.com)
