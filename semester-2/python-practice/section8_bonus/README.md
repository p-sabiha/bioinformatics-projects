# Section 8: Bonus — Advanced Problems (Problems 101–120)

**Problems:** 101–120 | **Difficulty:** Advanced to Expert | **Course:** Preview of Semester 3

---

## Why This Section

This section goes beyond the Semester 2 curriculum into Semester 3 territory.

The problems here touch on variant calling pipelines, structural variant detection, RNA-seq statistical modeling, and machine learning for genomics — topics that will be covered in depth in Semester 3 (AI/ML in Bioinformatics, High-Throughput Genomics) but that you can begin exploring now if you are curious and have time.

Completing these problems is not required to do well in Semester 2. However, working through even a few of them will give you a genuine head start on Semester 3 content and will make you a much stronger candidate for competitive research internships.

---

## Course Connection

**Preview of Semester 3:**
- AI/ML in Bioinformatics
- High-Throughput Genomics
- Advanced Sequence Analysis

These problems are what separates a student with good marks from one who is genuinely ready for research or industry.

---

## Important Note

**Tackle this section only after you are confident with sections 1–7.**

If you are still working on RNA-Seq normalization (Section 5) or have not implemented Needleman-Wunsch (Section 2), come back to this section later. Attempting advanced problems on a shaky foundation leads to frustration and reinforces misconceptions.

The right time to start this section is Week 15–16 of the roadmap, or in the Semester 2 break.

---

## Sub-Section A: Advanced Sequence Analysis (Problems 101–108)

These problems extend the alignment and sequence analysis skills from Section 2 into more sophisticated territory — the kind of tools used in modern genome assembly and read mapping software.

| # | Problem Title | One-line Description |
|---|---|---|
| 101 | Burrows-Wheeler Transform | Compute the BWT of a string — the data structure underlying BWA and Bowtie2 aligners |
| 102 | FM-Index Construction | Build an FM-index from a BWT; enables extremely fast pattern search in large genomes |
| 103 | Seed-and-Extend Alignment | Implement a simplified version of the seed-and-extend paradigm used in BLAST |
| 104 | De Bruijn Graph Assembly | Build a de Bruijn graph from k-mers and find an Eulerian path — the basis of genome assemblers like SPAdes |
| 105 | Overlap-Layout-Consensus Assembly | Implement a basic OLC assembler for short reads |
| 106 | Multiple Sequence Alignment — Progressive | Implement progressive multiple alignment (the approach used by ClustalW) |
| 107 | Profile HMM — Forward Algorithm | Implement the forward algorithm for a profile Hidden Markov Model |
| 108 | Repeat Masking by k-mer Frequency | Identify and mask repetitive regions in a genome by detecting high-frequency k-mers |

---

## Sub-Section B: Variant & Genomics Logic (Problems 109–115)

These problems go deeper into variant analysis and population genomics — topics directly relevant to clinical genomics careers and cancer biology research.

| # | Problem Title | One-line Description |
|---|---|---|
| 109 | Simple Variant Calling from BAM Pileup | Implement a minimal variant caller: given per-position base counts, call variants statistically |
| 110 | Copy Number Variation Detection | Detect CNVs by comparing read depth across genomic windows between two samples |
| 111 | Structural Variant Detection (Split Reads) | Identify structural variants from split-read signatures in alignment data |
| 112 | Somatic vs. Germline Variant Classification | Given tumor and matched normal VCFs, classify variants as somatic or germline |
| 113 | Population Stratification — PCA | Perform PCA on a genotype matrix to visualize population structure |
| 114 | Linkage Disequilibrium Calculation | Compute LD (r²) between pairs of SNPs from phased genotype data |
| 115 | Polygenic Risk Score Computation | Calculate a basic PRS from a list of risk alleles and their effect sizes |

---

## Sub-Section C: RNA-seq Data Science (Problems 116–120)

These problems bring machine learning and statistical modeling into RNA-Seq analysis — the approach used in modern computational biology papers.

| # | Problem Title | One-line Description |
|---|---|---|
| 116 | Negative Binomial Model for Count Data | Fit a negative binomial distribution to RNA-Seq count data; understand why it is preferred over Poisson |
| 117 | Batch Effect Detection and Correction | Detect technical batch effects in expression data using PCA and apply ComBat-style correction |
| 118 | Gene Co-expression Network | Build a co-expression network: compute pairwise gene correlations, threshold, and identify modules |
| 119 | Survival Analysis from Expression Data | Use expression levels to predict patient survival; implement a basic Cox regression setup |
| 120 | Machine Learning for DEG Classification | Train a random forest classifier to distinguish DEGs from non-DEGs using expression features |

---

## How to Approach This Section

Problems in sub-sections A and B are algorithm-heavy. For these:
- Read the algorithm description carefully before starting (Wikipedia often has good descriptions of BWT, de Bruijn graphs, etc.)
- Test with tiny toy examples first (a 10-base string, not a 1000-base sequence)
- Focus on correctness before efficiency

Problems in sub-section C are data-science-heavy. For these:
- Use pandas, numpy, and scipy freely — these are industry-standard tools and using them is correct, not cheating
- scikit-learn is appropriate for problem 120
- statsmodels is useful for problems 116 and 119

If you complete all 20 problems in this section, you will have built a portfolio that most Semester 3 students will not have. That is a genuine competitive advantage.
