# DNA Sequencing Quality Analysis

## Problem Statement

Next-generation sequencing (NGS) platforms produce millions of short DNA reads in **FASTQ format**. Each base in a read comes with a **Phred quality score** indicating the confidence of the base call. Before any downstream analysis (alignment, variant calling, assembly), a critical quality control (QC) step must be performed to:

- Assess overall sequencing quality
- Identify low-quality reads and positions
- Filter out unreliable data
- Check for sequencing biases (e.g., GC content skew)

This project implements a FASTQ quality analysis tool from scratch, similar in concept to the widely-used **FastQC** tool.

## Solution Approach

1. **Parse FASTQ** — Read the 4-line-per-record FASTQ format (header, sequence, separator, quality).
2. **Decode quality scores** — Convert ASCII-encoded Phred+33 quality characters to numeric scores.
3. **Per-read statistics** — Mean quality, length, GC content for each read.
4. **Per-position statistics** — Average quality at each position across all reads.
5. **Quality filtering** — Separate reads into pass/fail based on a mean quality threshold.
6. **GC content analysis** — Distribution of GC percentage across reads.
7. **Base composition** — Per-position nucleotide frequencies (detect bias).
8. **Report generation** — Comprehensive text summary and CSV outputs.

## Key Concepts

| Concept | Description |
|---|---|
| **FASTQ Format** | Text format storing sequences + quality scores (4 lines per read) |
| **Phred Quality Score** | Q = -10 * log10(P_error); Q30 means 1 in 1000 error rate |
| **Phred+33 Encoding** | ASCII character = chr(Q + 33); '!' = Q0, 'I' = Q40 |
| **Base Call** | The sequencer's determination of which nucleotide (A, T, G, C) is present |
| **GC Content** | Percentage of G + C bases in a sequence (species-specific expected range) |
| **Read Length** | Number of bases in a single sequencing read |
| **Quality Filtering** | Removing reads below a quality threshold to improve downstream results |
| **Per-position Quality** | Average quality at each position reveals systematic degradation patterns |
| **N Base** | Ambiguous base call — the sequencer could not determine the nucleotide |

## FASTQ Format Overview

```
@SEQ_ID description
GATCGATCGATCGATCGATC
+
IIIIIHHHHHGGGFFFEEDD
```

- **Line 1**: Header starting with `@`, followed by read ID and optional description
- **Line 2**: Raw nucleotide sequence (A, T, G, C, N)
- **Line 3**: Separator line starting with `+`
- **Line 4**: Quality scores as ASCII characters (same length as sequence)

## Phred Score Reference

| Score | Error Probability | Accuracy | ASCII (Phred+33) |
|-------|------------------|----------|-------------------|
| 10    | 1 in 10          | 90%      | `+`               |
| 20    | 1 in 100         | 99%      | `5`               |
| 30    | 1 in 1,000       | 99.9%    | `?`               |
| 40    | 1 in 10,000      | 99.99%   | `I`               |

## Files

```
03_dna_sequencing_quality/
├── README.md                     # This file
├── src/
│   └── quality_analysis.py       # Main QC analysis script
├── data/
│   └── sample_reads.fastq        # Sample FASTQ with ~50 reads
└── output/                       # Results written here
    ├── quality_report.txt        # Comprehensive text report
    ├── per_position_quality.csv  # Quality by position
    ├── per_read_stats.csv        # Stats for each read
    └── filtered_reads.fastq      # Reads passing quality filter
```

## How to Run

From inside the `semester-2/` folder:

| Windows (Command Prompt) | Linux / Mac (Terminal) |
|--------------------------|------------------------|
| `cd 03_dna_sequencing_quality` | `cd 03_dna_sequencing_quality` |
| `python src\quality_analysis.py` | `python3 src/quality_analysis.py` |

No external libraries required — uses only Python 3 standard library.

## Expected Output

1. **quality_report.txt** — Summary including:
   - Total reads, average length, average quality
   - Per-position quality profile
   - GC content distribution
   - Base composition summary
   - Filter results (pass/fail counts)
2. **per_position_quality.csv** — Position, mean quality, min, max, Q1, median, Q3
3. **per_read_stats.csv** — Read ID, length, mean quality, GC content, pass/fail
4. **filtered_reads.fastq** — Only reads passing the quality threshold (mean Q >= 20)

Example report snippet:
```
=== DNA Sequencing Quality Report ===
Total reads analyzed  : 50
Average read length   : 100 bp
Average quality score : 32.5
Reads passing filter  : 43 (86.0%)
Reads failing filter  : 7 (14.0%)
Mean GC content       : 48.2%
```

## Skills Demonstrated

- Parsing the FASTQ bioinformatics file format
- Phred quality score decoding and interpretation
- Statistical analysis (mean, median, quartiles, distribution)
- Sequence composition analysis (GC content, base frequencies)
- Data filtering and quality control
- Comprehensive report generation
- Clean Python 3 code with type hints and docstrings
