# Semester 2 Study Roadmap — Bioinformatics MSc

**Duration:** 16 weeks | **Main language:** Python | **Starting level:** Basic Python familiarity

---

## Courses This Semester

| Course | Credits | Priority | Code |
|---|---|---|---|
| Genomics & Transcriptomics | 4 | HIGH | CBS24CT606 |
| Biophysics & Proteomics | 4 | HIGH | CBS24CT607 |
| Sequence Analysis & Algorithms | 4 | HIGH | CBS24CT605 |
| Programming with Python | 4 | HIGH | CBS24DE602 |
| DBMS & Web Technologies | 2 | CIA only | CBS24DE603 |

---

## Phase 1 — Weeks 1–4: Python Foundations + DNA/Alignment Basics

**Goal:** Get comfortable with Python for biology. Build the foundation everything else rests on.

### Week 1 — Python Refresh + DNA Fundamentals
- Review Python: strings, lists, dicts, loops, functions, file I/O
- Read about the Central Dogma (DNA → RNA → Protein) — 1 hour
- Practice: Section 1, Problems 1–7 (critical path: 1 → 4 → 6 → 7)
- Set up your environment: Python 3, Biopython, Jupyter or VS Code

**Minimum Viable Week:** Do problems 1, 4, 6, 7 only. Four problems, solid foundation.

### Week 2 — RNA, Codons, Translation
- Practice: Section 1, Problems 8–14 (codon tables, translation, ORF finding)
- Read: RNA-Seq overview — what is gene expression and why do we measure it?
- Course link: This directly feeds into Genomics & Transcriptomics

**Minimum Viable Week:** Problems 8, 10, 12. Focus on translation and ORF logic.

### Week 3 — Protein Properties + Section 1 Wrap-up
- Practice: Section 1, Problems 15–20 (GC content, protein properties, reverse complement)
- Start reading about FASTA format — you will use it constantly
- Course link: Biophysics & Proteomics (amino acid properties)

**Minimum Viable Week:** Problems 15, 17, 20. Finish section 1.

### Week 4 — Sequence Alignment Introduction
- Practice: Section 2, Problems 21–24 (global/local alignment — EXAM CRITICAL)
- Learn: dynamic programming concept — understand the DP table by hand first
- Course link: Sequence Analysis & Algorithms
- Read: Needleman-Wunsch and Smith-Waterman algorithm descriptions

**Minimum Viable Week:** Problems 21 and 22 only. Needleman-Wunsch and Smith-Waterman are the non-negotiables.

---

## Phase 2 — Weeks 5–8: Core Bioinformatics + Projects 01–04

**Goal:** Apply Python to real biological questions. Complete four projects.

### Week 5 — Alignment Deep Dive + Project 03 (FASTQ Quality Control)
- Practice: Section 2, Problems 25–30
- Project 03: FASTQ Quality Control pipeline
  - Parse FASTQ files, compute per-base quality scores, filter low-quality reads
  - This is an essential NGS skill — every genomics paper starts here
- Course link: Genomics & Transcriptomics Practicals

**Minimum Viable Week:** Finish Project 03. Skip problems 25-30 if needed.

### Week 6 — Sequence Alignment Wrap-up + Project 06 (Pairwise Alignment)
- Practice: Section 2, Problems 31–35
- Project 06: Pairwise Alignment implementation
  - Implement NW and SW from scratch, add scoring matrices (BLOSUM62)
  - This will directly appear in your Sequence Analysis exam
- Course link: Sequence Analysis & Algorithms

**Minimum Viable Week:** Project 06 is mandatory this week. It is exam-critical.

### Week 7 — Mutations & Variants + Project 02 (Genome Annotation)
- Practice: Section 3, Problems 36–42 (SNPs, InDels, classification — VERY IMPORTANT)
- Learn: VCF file format — read the specification, understand CHROM/POS/REF/ALT columns
- Project 02: Genome Annotation
  - Parse GFF/GTF files, extract gene features, count genes per chromosome
- Course link: Genomics & Transcriptomics

**Minimum Viable Week:** Problems 36, 37, 38 + start Project 02.

### Week 8 — Proteomics + Project 04 (Protein Structure)
- Practice: Section 3, Problems 43–55
- Project 04: Protein Structure Analysis
  - Parse PDB files, analyze secondary structure, compute hydrophobicity
- Course link: Biophysics & Proteomics
- Project 01: Begin RNA-Seq pipeline setup (this is the most important project)

**Minimum Viable Week:** Project 04. Section 3 problems can be done on weekends.

---

## Phase 3 — Weeks 9–12: Algorithms + Advanced Topics + Projects 05–08

**Goal:** Handle larger data, implement core algorithms, tackle exam-level questions.

### Week 9 — File Handling + Project 01 (RNA-Seq) — MOST IMPORTANT WEEK
- Practice: Section 4, Problems 56–62 (FASTA, FASTQ, GFF parsing — the 3 critical formats)
- Project 01: RNA-Seq Differential Expression Analysis
  - Load expression matrix, normalize (TPM/RPKM), compute fold change, find DEGs
  - This is the single most important project — directly maps to your 4-credit course
- Course link: Genomics & Transcriptomics

**Minimum Viable Week:** Project 01 is the priority. Do not skip this.

### Week 10 — Gene Expression + File Handling Completion
- Practice: Section 4, Problems 63–70
- Practice: Section 5, Problems 71–75 (expression matrix, normalization, fold change, DEGs)
- Continue refining Project 01 — add volcano plots, heatmaps if time allows
- Course link: Genomics & Transcriptomics

**Minimum Viable Week:** Section 5 problems 71–74. These are exam problems.

### Week 11 — Algorithms + Project 08 (Phylogenetic Tree)
- Practice: Section 5, Problems 76–85
- Practice: Section 6, Problems 86–88 (hash maps, genome indexing, sliding window)
- Project 08: Phylogenetic Tree Construction
  - Compute pairwise distances, implement UPGMA/NJ clustering, visualize tree
- Course link: Sequence Analysis & Algorithms

**Minimum Viable Week:** Project 08 + problems 86–88.

### Week 12 — Project 05 (Mass Spec) + Project 07 (BLAST Parser)
- Project 05: Mass Spectrometry Data Analysis
  - Parse mzML/MGF files, match peptides to proteins
  - Course link: Biophysics & Proteomics
- Project 07: BLAST Output Parser
  - Parse XML/tabular BLAST output, filter by E-value, summarize hits
  - This is a tool you will use in every genomics/proteomics project
- Practice: Section 6, Problems 89–95

**Minimum Viable Week:** One of the two projects. Project 07 is quicker to complete.

---

## Phase 4 — Weeks 13–16: Full Pipelines + Web + Bonus

**Goal:** Integrate everything. Complete the final projects. Build something you can show.

### Week 13 — Data Structures Deep Dive + Interview Prep
- Practice: Section 7, Problems 96–100 (real-world / interview-level)
- Revisit: Section 3, Problems 50–55 (Ti/Tv ratio, variant annotation — interview favorites)
- Review all completed projects — clean up code, add docstrings, push to GitHub

**Minimum Viable Week:** Section 7 problems 96 and 97.

### Week 14 — Project 09 (Gene Database) — DBMS Course
- Project 09: Gene Database with SQL
  - Design schema, load gene data, write queries
  - Course link: DBMS & Web Technologies (CIA only — internal marks)
- Practice: Any remaining Section 6-7 problems you have not completed

**Minimum Viable Week:** Get Project 09 working with basic queries. CIA submission matters.

### Week 15 — Project 10 (Web Dashboard) + Section 8 Start
- Project 10: Gene Expression Web Dashboard
  - Flask/Streamlit app, visualize expression data, upload FASTA/FASTQ
  - Portfolio piece for internship applications
- Start Section 8 if time permits — Bonus problems 101–108

**Minimum Viable Week:** Project 10 skeleton — even a basic Streamlit app counts.

### Week 16 — Revision + Exam Prep
- Revise: Section 1 (DNA basics), Section 2 (alignment algorithms), Section 5 (RNA-Seq)
- Revise: All project code — understand every line you wrote
- Practice: Section 7 problems 96–100 again under time pressure
- Rest before exams

**Minimum Viable Week:** Revise section 2 (alignment) and section 5 (expression). These are most likely to appear in exams.

---

## Priority Projects — Ranked by Importance

| Rank | Project | Course Link | Reason |
|---|---|---|---|
| 1 | **Project 01 — RNA-Seq** | Genomics & Transcriptomics (4cr, HIGH) | Directly maps to the highest-priority course. Differential expression is a core exam and interview topic. |
| 2 | **Project 06 — Pairwise Alignment** | Sequence Analysis & Algorithms | NW and SW will appear in your exam. Implementing them from scratch is the best way to understand them. |
| 3 | **Project 04 — Protein Structure** | Biophysics & Proteomics | PDB parsing and secondary structure are central to the Proteomics course. |
| 4 | **Project 03 — FASTQ Quality** | Genomics & Transcriptomics Practicals | Every NGS pipeline starts here. Practical skill that appears in practicals and interviews. |
| 5 | **Project 08 — Phylogenetic Tree** | Sequence Analysis & Algorithms | Tree-building algorithms (UPGMA, NJ) are taught in the algorithms component. |
| 6 | **Project 02 — Genome Annotation** | Genomics & Transcriptomics | GFF/GTF parsing and gene feature extraction are practical skills for the Genomics course. |
| 7 | **Project 07 — BLAST Parser** | General bioinformatics skill | BLAST is used in every lab. Parsing its output is a must-have practical skill. |
| 8 | **Project 05 — Mass Spec** | Biophysics & Proteomics | Proteomics data analysis — important for the course but narrower in application than the top projects. |
| 9 | **Project 09 — Gene Database** | DBMS & Web Tech (CIA only) | Internal assessment only. Build it to secure CIA marks, not for exam prep. |
| 10 | **Project 10 — Web Dashboard** | Portfolio / DBMS CIA | Not exam-relevant. Best value as a portfolio piece for internship applications. |

---

## Priority Practice Problems — Ranked by Exam Relevance

### Tier 1 — Do These First (Exam Essential)

**Section 1 — DNA/RNA/Protein Basics (Problems 1–20)**
Foundation for everything. Every other section assumes you know this. Do all 20, prioritizing the critical path: 1 → 4 → 6 → 7 → 10.

**Section 2 — Sequence Alignment (Problems 21–35)**
Directly assessed in Sequence Analysis & Algorithms. Problems 21, 22, 23, 24 are the four you must be able to solve in an exam. Understand the DP table, not just the code.

**Section 5 — Gene Expression (Problems 71–85)**
Directly assessed in Genomics & Transcriptomics. Problems 71, 72, 74, 75 (read matrix, normalize, fold change, DEGs) are the ones most likely to appear.

### Tier 2 — High Priority (Interviews + Practicals)

**Section 3 — Mutations & Variants (Problems 36–55)**
VERY IMPORTANT for interviews. Clinical genomics, cancer research, and precision medicine all hinge on variant analysis. Critical problems: 36, 37, 38, 42, 50 (SNPs, InDels, classify, VCF format, Ti/Tv ratio).

**Section 4 — File Handling (Problems 56–70)**
Real bioinformatics is 70% file parsing. Critical formats: FASTA (56), FASTQ (58), GFF (62). Do these three minimum.

### Tier 3 — Good to Know (Interviews + Performance)

**Section 6 — Data Structures (Problems 86–95)**
Makes your code 10x faster and impresses interviewers. Focus on 86, 87, 88 (dict lookups, genome indexing, sliding window). Do after Tier 1 and Tier 2 are solid.

**Section 7 — Real-World Problems (Problems 96–100)**
Five problems that simulate actual interviews. Do them only after sections 1–5 are complete. If you can solve all five, you are ready for an internship.

### Tier 4 — Bonus (Sem 3 Preview)

**Section 8 — Bonus (Problems 101–120)**
Goes beyond Sem 2 into variant calling pipelines, structural variants, and RNA-seq data science. Tackle only after you are confident with sections 1–7.

---

## Daily Practice Tip

**30 minutes a day beats 4 hours on Sunday.** Open one problem every morning before class. Read it, think about the biology first, then write the code. You do not need to finish it the same day — returning to a half-solved problem the next morning is how the understanding sticks.

Keep a small notebook (or a `notes.md` file) where you write — in your own words — what each problem is teaching you biologically, not just what the code does.

---

## Minimum Viable Week

If you are swamped with assignments, practicals, or exams from other courses, do this and only this:

1. One problem from the highest-priority section you are currently in
2. Make progress on the current priority project (even 30 minutes of reading the project README counts)
3. Review your notes from the previous week for 10 minutes

Do not miss two weeks in a row. Consistency over intensity.
