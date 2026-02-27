# Project 6: Pairwise Sequence Alignment

## Problem Statement

Sequence alignment is one of the most fundamental operations in bioinformatics.
By aligning two biological sequences (DNA, RNA, or protein), we can identify
regions of similarity that may indicate functional, structural, or evolutionary
relationships. Two classical dynamic programming algorithms form the foundation
of sequence alignment:

- **Needleman-Wunsch (1970):** Global alignment — aligns sequences end-to-end
- **Smith-Waterman (1981):** Local alignment — finds the best matching subsequence

This project implements both algorithms from scratch with detailed step-by-step
logic, configurable scoring schemes, traceback visualization, and alignment
statistics.

## Background

### Why Align Sequences?

- Identify homologous genes across species (evolutionary relationships)
- Find conserved functional domains in proteins
- Predict protein structure and function from similar known sequences
- Detect mutations, insertions, and deletions between sequences

### Dynamic Programming Approach

Both algorithms build a scoring matrix where each cell `F(i, j)` represents
the optimal alignment score of the first `i` characters of sequence 1 and
the first `j` characters of sequence 2.

At each cell, three choices are considered:

| Choice      | Meaning                          | Score contribution           |
|-------------|----------------------------------|------------------------------|
| Diagonal    | Align seq1[i] with seq2[j]       | F(i-1, j-1) + match/mismatch |
| Up          | Align seq1[i] with a gap (-)     | F(i-1, j) + gap_penalty       |
| Left        | Align seq2[j] with a gap (-)     | F(i, j-1) + gap_penalty       |

### Needleman-Wunsch vs Smith-Waterman

| Feature            | Needleman-Wunsch         | Smith-Waterman           |
|--------------------|--------------------------|--------------------------|
| Alignment type     | Global (end-to-end)      | Local (best subsequence) |
| Initialization     | First row/col = gap cost | First row/col = 0        |
| Recurrence minimum | No floor                 | Floor at 0               |
| Traceback start    | Bottom-right corner      | Highest-scoring cell     |
| Traceback end      | Top-left corner (0,0)    | Cell with score 0        |
| Best for           | Similar-length sequences | Finding conserved regions |

### Scoring Scheme

- **Match score:** Reward for aligning identical characters (e.g., +2)
- **Mismatch penalty:** Cost for aligning different characters (e.g., -1)
- **Gap penalty:** Cost for introducing a gap/indel (e.g., -2)

Real-world tools use substitution matrices (BLOSUM62, PAM250) for proteins
and more complex affine gap penalties, but linear scoring is the educational
foundation.

## Solution Approach

1. Parse input sequences from FASTA file
2. Build the scoring matrix using dynamic programming
3. Perform traceback to recover the optimal alignment
4. Display the alignment with match/mismatch/gap indicators
5. Calculate alignment statistics (score, identity, similarity, gaps)
6. Compare global vs local alignment results

## Key Concepts

- Dynamic programming (optimal substructure, overlapping subproblems)
- Scoring matrices and gap penalties
- Matrix initialization differences (global vs local)
- Traceback algorithms for alignment recovery
- Alignment quality metrics (identity, similarity, coverage)
- Global vs local alignment trade-offs

## Files

```
06_pairwise_sequence_alignment/
├── README.md
├── src/
│   └── alignment.py           # Main alignment script
├── data/
│   └── sequences.fasta        # Sample sequence pairs
└── output/                    # Results written here
```

## How to Run

From inside the `semester-2/` folder:

| Windows (Command Prompt) | Linux / Mac (Terminal) |
|--------------------------|------------------------|
| `cd 06_pairwise_sequence_alignment` | `cd 06_pairwise_sequence_alignment` |
| `python src\alignment.py` | `python3 src/alignment.py` |

No external dependencies required — uses only Python 3 standard library.

## Expected Output

- Needleman-Wunsch (global) alignment with score matrix visualization
- Smith-Waterman (local) alignment with score matrix visualization
- Aligned sequences with match/mismatch indicators
- Alignment statistics: score, identity %, gaps %, alignment length
- Side-by-side comparison of global vs local results
- Results saved to `output/alignment_report.txt`

## Skills Demonstrated

- Dynamic programming algorithm implementation
- Matrix construction and traceback logic
- FASTA file parsing
- Alignment visualization and formatting
- Statistical analysis of alignment quality
- Comparison of algorithmic approaches
- Clear, educational code documentation
