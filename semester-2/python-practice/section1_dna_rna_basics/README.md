# Section 1: DNA / RNA / Protein Basics (Problems 1–20)

**Problems:** 1–20 | **Difficulty:** Beginner | **Do these first — before any other section**

---

## Why This Section

These are the building blocks every bioinformatician must know cold. Before you can align sequences, call variants, or analyze RNA-Seq data, you need to be able to manipulate DNA and RNA strings fluently in Python. Think of this section as learning to walk before you run.

Every single other section in this practice set assumes you can do these operations without thinking about them.

---

## Biological Context — The Central Dogma

The Central Dogma of molecular biology describes how genetic information flows in a cell:

```
DNA  →  (Transcription)  →  RNA  →  (Translation)  →  Protein
```

- **DNA** is the master blueprint stored in the nucleus. It is double-stranded, using the bases A, T, G, C.
- **Transcription** converts DNA into messenger RNA (mRNA). The RNA polymerase reads the DNA template strand and produces an mRNA strand. T in DNA becomes U in RNA.
- **mRNA** carries the code out of the nucleus to the ribosome. It is single-stranded, using A, U, G, C.
- **Translation** reads the mRNA in triplets called **codons** (e.g., AUG = start / Met, UAA = stop). Each codon specifies one amino acid.
- **Protein** is the functional molecule — enzymes, receptors, structural components.

In Python, DNA and RNA sequences are just strings. Most bioinformatics begins with reading, manipulating, and comparing these strings.

---

## Course Connections

| Course | How This Section Helps |
|---|---|
| Genomics & Transcriptomics (CBS24CT606) | GC content, transcription, complement — all foundational for reading genomics papers |
| Sequence Analysis & Algorithms (CBS24CT605) | You cannot implement alignment algorithms without knowing how to handle sequence strings |
| Programming with Python (CBS24DE602) | String manipulation, dictionaries (codon tables), list comprehensions — core Python skills |

---

## Critical Path — Start Here

If you are pressed for time, do these five problems first, in this order:

```
Problem 1  →  Problem 4  →  Problem 6  →  Problem 7  →  Problem 10
```

| Problem | What it teaches |
|---|---|
| 1 | Count A, T, G, C — the first thing you do with any sequence |
| 4 | Reverse complement — the most fundamental DNA operation in bioinformatics |
| 6 | Transcribe DNA to RNA — T becomes U, this is where gene expression begins |
| 7 | Translate RNA to protein — read codons, produce amino acids |
| 10 | ORF finding — locate where a gene starts (ATG) and stops in a sequence |

These five cover the entire Central Dogma in code. Once you have done them, the remaining 15 problems will feel much easier.

---

## All 20 Problems

| # | Problem Title | One-line Description |
|---|---|---|
| 1 | Count Nucleotides | Count the frequency of A, T, G, C in a DNA sequence |
| 2 | GC Content | Calculate the percentage of G and C bases in a DNA sequence |
| 3 | Reverse a DNA Sequence | Reverse the order of bases in a sequence |
| 4 | Reverse Complement | Find the reverse complement of a DNA strand |
| 5 | Validate DNA Sequence | Check if a string is a valid DNA sequence (only A/T/G/C) |
| 6 | Transcribe DNA to RNA | Convert a DNA sequence to its RNA equivalent (T → U) |
| 7 | Translate RNA to Protein | Translate an mRNA sequence into a protein sequence using a codon table |
| 8 | Find Start and Stop Codons | Locate ATG (start) and UAA/UAG/UGA (stop) codons in a sequence |
| 9 | Split into Codons | Divide an RNA/DNA sequence into triplets (codons) |
| 10 | Find Open Reading Frames | Find all ORFs from ATG to stop codon in a sequence |
| 11 | Longest ORF | Return the longest ORF in a sequence |
| 12 | Protein Molecular Weight | Estimate the molecular weight of a protein from its amino acid sequence |
| 13 | Amino Acid Frequency | Count how often each amino acid appears in a protein sequence |
| 14 | Palindromic Sequences | Detect palindromic sequences in DNA (common at restriction enzyme sites) |
| 15 | Find Motif Occurrences | Find all positions where a motif (e.g., TATA box) appears in a sequence |
| 16 | Overlapping Motifs | Find motif occurrences including overlapping matches |
| 17 | Compare Two Sequences | Count mismatches between two same-length sequences |
| 18 | Percent Identity | Calculate the percentage of identical positions between two sequences |
| 19 | Low Complexity Regions | Detect repetitive or low-complexity stretches in a sequence |
| 20 | Random DNA Generator | Generate a random DNA sequence of a given length |

---

## Tips Before You Start

- Use Python dictionaries for codon tables — do not hardcode a long if-elif chain.
- The reverse complement is the most-used operation in all of bioinformatics. Write it once, write it cleanly, and reuse it.
- GC content is a simple calculation but it appears constantly — in genome quality assessment, primer design, and species identification.
- For ORF finding (problem 10), think about all three reading frames (start at index 0, 1, or 2). The reverse strand adds three more — six total.
- When in doubt, test with a short known sequence. E.g., `ATG AAA TAA` should translate to `Met-Lys-Stop`.
