# Project 7: BLAST Result Parser

## Problem Statement

BLAST (Basic Local Alignment Search Tool) is one of the most widely used bioinformatics
tools for finding regions of similarity between biological sequences. When running BLAST
against large databases, the output can contain thousands of hits that need to be parsed,
filtered, and analyzed programmatically.

This project builds a parser for BLAST tabular output format (outfmt 6), enabling
automated analysis of sequence homology search results.

## Key Concepts

### BLAST (Basic Local Alignment Search Tool)
BLAST compares a query sequence against a database of sequences to find regions of
local similarity. It uses a heuristic approach that approximates the Smith-Waterman
algorithm, trading some sensitivity for dramatically faster execution.

### E-value (Expect Value)
The E-value describes the number of hits one can "expect" to see by chance when
searching a database of a particular size. Lower E-values indicate more significant
matches:
- E-value < 1e-50: Nearly identical sequences
- E-value < 1e-10: Homologous sequences (high confidence)
- E-value < 0.01: Likely homologous
- E-value > 1: Likely not significant

### Bit Score
The bit score is a normalized version of the raw alignment score, independent of the
database size. Higher bit scores indicate better alignments. Unlike E-values, bit scores
are comparable across different database sizes.

### Percent Identity
The percentage of identical nucleotides or amino acids in the aligned region. Higher
identity suggests closer evolutionary relationship.

### Sequence Homology
Homologous sequences share a common evolutionary ancestor. Homology is inferred from
significant sequence similarity detected by tools like BLAST.

### BLAST Tabular Format (outfmt 6)
The tabular format contains 12 columns:
1. qseqid   - Query sequence ID
2. sseqid   - Subject (database) sequence ID
3. pident   - Percentage of identical matches
4. length   - Alignment length
5. mismatch - Number of mismatches
6. gapopen  - Number of gap openings
7. qstart   - Start of alignment in query
8. qend     - End of alignment in query
9. sstart   - Start of alignment in subject
10. send    - End of alignment in subject
11. evalue  - E-value
12. bitscore - Bit score

## Solution Approach

1. **Parse** BLAST tabular output into structured data (dataclass objects)
2. **Filter** results by E-value threshold and percent identity
3. **Group** hits by query sequence
4. **Identify** the best hit per query (lowest E-value)
5. **Calculate** summary statistics across all hits
6. **Report** findings with formatted tables

## Files

```
07_blast_result_parser/
├── README.md
├── src/
│   └── blast_parser.py      # Main parsing and analysis script
├── data/
│   └── blast_results.tsv    # Sample BLAST tabular output (~50 hits)
└── output/                  # Directory for results
```

## How to Run

From inside the `semester-2/` folder:

| Windows (Command Prompt) | Linux / Mac (Terminal) |
|--------------------------|------------------------|
| `cd 07_blast_result_parser` | `cd 07_blast_result_parser` |
| `python src\blast_parser.py` | `python3 src/blast_parser.py` |

### Command-line options:

> **Note:** File path arguments (e.g. `data/blast_results.tsv`) use forward slashes — these work on Windows too when passed as script arguments.

```
# Default run (uses data/blast_results.tsv)
python src/blast_parser.py

# Custom E-value threshold
python src/blast_parser.py --evalue 1e-20

# Custom percent identity threshold
python src/blast_parser.py --identity 90.0

# Custom input file
python src/blast_parser.py --input data/blast_results.tsv

# Save report to file
python src/blast_parser.py --output output/report.txt

# Combine options
python src/blast_parser.py --evalue 1e-10 --identity 80.0 --output output/report.txt
```

## Expected Output

```
============================================================
           BLAST RESULT ANALYSIS REPORT
============================================================

Input file: data/blast_results.tsv
E-value threshold: 1.00e-05
Identity threshold: 0.0%

------------------------------------------------------------
SUMMARY STATISTICS
------------------------------------------------------------
Total hits parsed:          50
Hits passing filters:       42
Unique query sequences:     8
Unique subject sequences:   35

Identity statistics:
  Mean:    82.45%
  Median:  85.20%
  Min:     45.30%
  Max:     100.00%

E-value distribution:
  < 1e-100:  5 hits
  < 1e-50:   12 hits
  < 1e-10:   18 hits
  < 1e-05:   7 hits

------------------------------------------------------------
BEST HIT PER QUERY SEQUENCE
------------------------------------------------------------
Query: seq1  ->  Best hit: sp|P12345  (Identity: 99.1%, E-value: 0.0e+00)
Query: seq2  ->  Best hit: sp|Q67890  (Identity: 95.3%, E-value: 1.2e-150)
...

------------------------------------------------------------
DETAILED RESULTS BY QUERY
------------------------------------------------------------
Query: seq1 (6 hits)
  1. sp|P12345   Identity: 99.1%  E-value: 0.0e+00   Score: 1205.0
  2. sp|P12346   Identity: 87.5%  E-value: 3.2e-95    Score: 890.0
  ...
```

## Skills Demonstrated

- File I/O and TSV parsing
- Data classes and type hints
- Statistical calculations (mean, median, distribution)
- Command-line argument parsing (argparse)
- Data filtering and grouping
- Formatted text report generation
- Understanding of BLAST and sequence homology concepts
