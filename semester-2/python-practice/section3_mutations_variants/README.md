# Section 3: Mutations & Variants (Problems 36–55)

**Problems:** 36–55 | **Difficulty:** Intermediate | **Course:** Genomics & Transcriptomics (CBS24CT606)

---

## Why This Section

**VERY IMPORTANT for interviews.**

Variant analysis is the core of modern clinical genomics. Every cancer sequencing study, every population genetics project, every precision medicine pipeline asks the same fundamental question: what changed in this genome, and what does that change mean?

When you apply for a bioinformatics internship or job — even at the MSc level — you are very likely to be asked questions from this domain. Interviewers at genomics companies and research labs want to know if you understand SNPs, InDels, and the VCF format. These problems teach you exactly that.

---

## Course Connection

**Genomics & Transcriptomics (CBS24CT606)** — 4 credits, HIGH priority

Variant calling and annotation are covered in the transcriptomics and genomics modules. Understanding how to work with variants computationally — not just conceptually — will strengthen both your practical exam performance and your ability to follow the research papers discussed in class.

---

## Key Format to Know: VCF

VCF (Variant Call Format) is the standard file format for storing genetic variants. You will encounter it in every sequencing project. A VCF file has a header section (lines starting with `#`) and data lines. Each data line represents one variant:

```
CHROM   POS     ID      REF     ALT     QUAL    FILTER  INFO
chr1    925952  rs1234  G       A       50      PASS    DP=30;AF=0.5
```

- **CHROM:** chromosome
- **POS:** position (1-based)
- **REF:** reference allele (what is in the reference genome)
- **ALT:** alternate allele (what was found in this sample)
- **QUAL:** quality score for the variant call
- **FILTER:** PASS means the variant passed all quality filters
- **INFO:** additional annotations (depth, allele frequency, etc.)

Learn to read and parse VCF files. Problem 42 covers this directly.

---

## Types of Variants You Need to Know

| Variant Type | Definition | Example |
|---|---|---|
| SNP (Single Nucleotide Polymorphism) | A single base change | G → A |
| InDel | Insertion or deletion of one or more bases | ATG → AT (deletion of G) |
| Synonymous SNP | Amino acid does NOT change | codon GGA (Gly) → GGG (Gly) |
| Non-synonymous SNP | Amino acid DOES change | codon GGA (Gly) → GAA (Glu) |
| Nonsense mutation | Creates a premature stop codon | GGA (Gly) → TGA (Stop) |
| Frameshift | InDel not divisible by 3 — shifts the reading frame | Catastrophic for the protein |
| Ti/Tv ratio | Ratio of transitions (A↔G, C↔T) to transversions (A↔C, A↔T, G↔C, G↔T) | Expected ~2.0–2.1 in human exomes |

---

## Critical Problems — Start With These

| Problem | Title | Why It Matters |
|---|---|---|
| **36** | Identify SNPs | Find positions where two sequences differ by a single base |
| **37** | Identify InDels | Detect insertions and deletions between a query and reference |
| **38** | Classify Mutations | Classify a mutation as synonymous, non-synonymous, nonsense, or frameshift |
| **42** | Parse a VCF File | Read a VCF file, extract variants, filter by quality |
| **50** | Transition/Transversion Ratio | Compute the Ti/Tv ratio — a quality metric for variant calling |

These five problems cover the most commonly asked topics in both exams and interviews.

---

## All 20 Problems

| # | Problem Title | One-line Description |
|---|---|---|
| 36 | Identify SNPs Between Two Sequences | Compare two aligned sequences and report all single-base differences |
| 37 | Identify InDels | Detect insertions and deletions in an alignment using gap characters |
| 38 | Classify Mutations | Given a codon change, classify the mutation type (syn/non-syn/nonsense/frameshift) |
| 39 | Simulate a Random SNP | Introduce a random SNP at a specified or random position in a sequence |
| 40 | Introduce Frameshift Mutation | Insert or delete one base and show the effect on downstream translation |
| 41 | Mutation Rate Calculation | Given the number of mutations and sequence length, calculate mutation rate |
| 42 | Parse VCF File | Read a VCF file, parse each variant, filter by QUAL score and FILTER column |
| 43 | Write a VCF Record | Given variant information, construct a properly formatted VCF line |
| 44 | Allele Frequency from VCF | Extract allele frequency (AF) values from the INFO field of a VCF file |
| 45 | Filter Variants by Depth | Keep only variants with read depth (DP) above a threshold |
| 46 | Annotate Variants | Given a VCF and a gene annotation, label each variant with the gene it falls in |
| 47 | Synonymous vs Non-Synonymous Ratio (dN/dS) | Compute the ratio of non-synonymous to synonymous substitution rates |
| 48 | Mutation Spectrum | Count each type of mutation (A>T, A>G, etc.) and visualize the spectrum |
| 49 | Hotspot Detection | Identify regions of a sequence with unusually high variant density |
| 50 | Transition/Transversion Ratio | Count transitions and transversions; compute Ti/Tv ratio |
| 51 | Hardy-Weinberg Equilibrium | Given allele counts, test whether a population is in HWE |
| 52 | Heterozygosity Calculation | Calculate observed and expected heterozygosity from genotype data |
| 53 | Population Variant Summary | Given variants from multiple samples, compute per-sample and per-variant statistics |
| 54 | Variant Impact on Protein | Given a coding SNP, determine which amino acid change it causes |
| 55 | Compound Heterozygosity | Identify cases where a gene has two different heterozygous variants (one per allele) |

---

## Tips

- Master the VCF format before attempting problems 42–55. Read the first 20 lines of any VCF file manually before writing parsing code.
- For classifying mutations (problem 38), build a codon table as a dictionary and look up both the original and mutated codons.
- The Ti/Tv ratio (problem 50) is a standard quality control metric. In human whole-exome sequencing, a Ti/Tv ratio below 2.0 can indicate sequencing errors. Interviewers love asking about this.
- dN/dS (problem 47) is a powerful evolutionary analysis concept. A ratio > 1 indicates positive selection, < 1 indicates purifying selection, = 1 indicates neutral evolution.
