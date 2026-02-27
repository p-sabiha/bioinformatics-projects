# Section 7: Real-World / Interview-Level Problems (Problems 96–100)

**Problems:** 96–100 | **Difficulty:** Advanced | **Course:** Capstone — combines everything

---

## Why This Section

These five problems simulate actual bioinformatics job interviews and research work.

If you can solve all five, you are ready for an internship.

This is not just a metric — it is a practical statement. Bioinformatics internship interviews at research institutes, pharma companies, and biotech startups commonly ask problems exactly like these. They are not trick questions; they are realistic tasks that a junior bioinformatics analyst would be expected to handle on their first week.

Each problem integrates multiple skills from the earlier sections:
- Parsing biological file formats
- Implementing an algorithm
- Making design decisions (what data structure to use, how to handle edge cases)
- Producing a clean, interpretable output

---

## Course Connection

**Capstone** — this section combines skills from all four high-priority courses:
- DNA/protein manipulation (Genomics & Transcriptomics)
- Alignment algorithms (Sequence Analysis & Algorithms)
- File parsing (Programming with Python)
- Data analysis (Genomics & Transcriptomics)

There is no single course that owns this section. It is the synthesis.

---

## Important Note

Do sections 1–5 before attempting these problems.

Specifically:
- You need to be comfortable with file parsing (Section 4) before problem 96
- You need to have implemented alignment (Section 2) before problem 98
- You need to understand expression analysis (Section 5) before problem 100

Attempting these problems early is possible, but you will struggle without the foundation. Come back to them in Week 13 of the roadmap — they will feel much more manageable then.

---

## All 5 Problems

| # | Problem Title | Difficulty | Description |
|---|---|---|---|
| 96 | End-to-End FASTQ Quality Pipeline | Hard | Given a raw FASTQ file: parse reads, compute per-base quality statistics, filter low-quality reads, trim adapters, and output a clean FASTA with a summary report. Integrates Sections 1 and 4. |
| 97 | Variant Calling from Pileup Data | Hard | Given a simplified pileup file (per-position read coverage and base calls), identify likely SNPs, compute allele frequencies, and output a VCF. Integrates Sections 1 and 3. |
| 98 | Pairwise Alignment Benchmarking Tool | Hard | Implement both NW and SW alignment, run both on a set of sequence pairs, compare scores and running time, and generate a summary comparison. Integrates Section 2. |
| 99 | Genome Feature Annotation Pipeline | Very Hard | Given a FASTA genome and a GFF annotation file, extract all CDS sequences, translate them to protein, compute properties (length, MW, pI, GC%), and write a multi-format report. Integrates Sections 1, 4. |
| 100 | Mini RNA-Seq Differential Expression Pipeline | Very Hard | Given a raw count matrix and sample metadata (two conditions, biological replicates), perform CPM normalization, compute fold changes with basic statistical testing (t-test), identify DEGs, and produce a volcano plot data file and summary report. Integrates Sections 4 and 5. |

---

## How to Approach These Problems

**Do not start by writing code.** Read the problem, then answer these questions on paper first:

1. What are the inputs? What file formats do I need to parse?
2. What is the expected output?
3. What algorithms or methods does this require?
4. What data structures will I use?
5. What edge cases should I handle?

Then write the code in stages, testing each stage before moving to the next.

**Time yourself.** A realistic expectation for an interview-style problem: 45–90 minutes. If you can solve problem 96 or 100 cleanly in under 90 minutes, you are interview-ready.

**Code quality matters here.** Add docstrings to your functions. Handle exceptions (what if the file does not exist? what if a read has zero length?). Produce output that a non-programmer could understand.
