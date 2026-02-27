# Section 2: Sequence Alignment & Comparison (Problems 21–35)

**Problems:** 21–35 | **Difficulty:** Intermediate | **Course:** Sequence Analysis & Algorithms (CBS24CT605)

---

## Why This Section

Sequence alignment is the algorithmic backbone of bioinformatics. Every time a researcher asks "how similar are these two sequences?", "where did this mutation occur?", or "is this protein related to that one?", alignment is the answer.

Needleman-Wunsch (global alignment) and Smith-Waterman (local alignment) are the two algorithms you will be examined on. They are also the foundation for tools like BLAST, BWA, and Bowtie — tools used in every modern genomics lab.

Do not skip this section. Problems 21 and 22 in particular will appear in your exam.

---

## Course Connection

**Sequence Analysis & Algorithms (CBS24CT605)** — 4 credits, HIGH priority

This is the course where alignment algorithms are taught formally. The programming component of this course expects you to implement these algorithms, not just use them as black boxes. Doing all 15 problems here will give you a strong advantage in both the theory exam and the practical exam.

---

## Key Concepts to Understand Before Starting

You should understand these concepts before writing a single line of code. If you are unclear on any of them, read about them first — the code will not make sense without the conceptual foundation.

**Dynamic Programming (DP)**
Both NW and SW use a technique called dynamic programming. The idea: break a big problem (align two long sequences) into many small overlapping subproblems (align prefixes), solve each subproblem once, store the answer in a table (matrix), and use stored answers to build up to the full solution.

Before coding, try filling in a DP alignment matrix by hand for two short sequences (5–6 bases). This will save you hours of debugging later.

**Scoring Matrix**
Not all matches and mismatches are equal. A BLOSUM62 matrix (for proteins) assigns higher scores to substitutions that are common in evolution (e.g., Leu → Ile is conservative) and lower scores to rare substitutions (e.g., Trp → Gly). For DNA, a simple +1 / -1 scoring is often used.

**Gap Penalty**
Opening a gap in a sequence costs a penalty. You can use:
- **Linear gap penalty:** same penalty for every gap position (e.g., -2 per gap)
- **Affine gap penalty:** a higher cost to open a gap + a lower cost to extend it (e.g., gap open = -10, gap extend = -0.5). This is more biologically realistic.

**Global vs. Local Alignment**
- **Global (Needleman-Wunsch):** aligns the full length of both sequences end-to-end. Used when sequences are similar in length and you expect similarity across the entire length.
- **Local (Smith-Waterman):** finds the best-matching sub-region between two sequences. Used when you want to find a conserved domain within a longer sequence.

---

## Critical Problems — These Are Exam-Essential

| Problem | Title | Why It Matters |
|---|---|---|
| **21** | Needleman-Wunsch Global Alignment | Classic global alignment — will appear in the exam |
| **22** | Smith-Waterman Local Alignment | Classic local alignment — will appear in the exam |
| **23** | Alignment with BLOSUM62 | Protein alignment using a real scoring matrix |
| **24** | Affine Gap Penalty Alignment | Biologically realistic gap handling — often asked in theory questions |

If you can implement problems 21–24 from memory (or near-memory), you are exam-ready for this course.

---

## All 15 Problems

| # | Problem Title | One-line Description |
|---|---|---|
| 21 | Needleman-Wunsch Global Alignment | Implement full global alignment with linear gap penalty and traceback |
| 22 | Smith-Waterman Local Alignment | Implement local alignment; return the highest-scoring local region |
| 23 | Protein Alignment with BLOSUM62 | Use the BLOSUM62 scoring matrix for amino acid alignment |
| 24 | Affine Gap Penalty Alignment | Implement global alignment with separate gap-open and gap-extend penalties |
| 25 | Pairwise Similarity Score | Compute a normalized similarity score for two sequences |
| 26 | Alignment Identity & Coverage | Calculate percent identity and coverage from an alignment result |
| 27 | Multiple Sequence Alignment — Consensus | Build a simple consensus sequence from multiple aligned sequences |
| 28 | Dot Matrix Plot | Generate a dot matrix (dotplot) to visually compare two sequences |
| 29 | Edit Distance | Compute the minimum number of insertions, deletions, and substitutions between two strings |
| 30 | Longest Common Subsequence | Find the longest subsequence (not necessarily contiguous) shared by two sequences |
| 31 | Longest Common Substring | Find the longest contiguous stretch shared between two sequences |
| 32 | k-mer Distance | Compute sequence distance based on shared k-mers |
| 33 | Profile Matrix from Alignment | Build a position-specific scoring matrix (PSSM) from a multiple alignment |
| 34 | Semi-Global Alignment | Align a short read to a long reference without penalizing end gaps |
| 35 | Alignment Visualization | Format and print an alignment with match/mismatch/gap symbols |

---

## Recommended Order

Work through 21 → 22 → 23 → 24 first. Then do 25–26 to understand how to evaluate alignment quality. Problems 27–35 are good practice but lower exam priority.

**Study tip:** After implementing Needleman-Wunsch (problem 21), try to explain it to yourself out loud — why does the algorithm work? What is it actually computing in each cell of the matrix? If you can explain it without looking at your code, you can answer an exam theory question about it.
