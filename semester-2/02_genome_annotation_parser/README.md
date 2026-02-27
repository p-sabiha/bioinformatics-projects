# Genome Annotation Parser

## Problem Statement

After a genome is sequenced and assembled, the next critical step is **genome annotation** — identifying the location and structure of all functional elements (genes, exons, regulatory regions, etc.) within the genome.

Annotation data is stored in standardised formats like **GFF3** (Generic Feature Format version 3). Bioinformaticians routinely parse these files to extract gene models, compute genome statistics, and feed downstream analyses (e.g., variant annotation, comparative genomics).

This project builds a GFF3 parser from scratch that extracts biologically meaningful statistics from a genome annotation file.

## Solution Approach

1. **Parse GFF3** — Read and validate GFF3 format lines (skip comments/directives).
2. **Build feature objects** — Store each feature with its seqid, source, type, coordinates, strand, and attributes.
3. **Compute statistics** — Total gene count, average gene length, exon count per gene, feature type distribution.
4. **Identify extremes** — Longest and shortest genes per chromosome.
5. **Chromosome grouping** — Summarise features per chromosome/scaffold.
6. **Report generation** — Write a comprehensive text report and a CSV summary.

## Key Concepts

| Concept | Description |
|---|---|
| **Genome Annotation** | Identifying genes and functional elements on a genome sequence |
| **GFF3 Format** | Tab-delimited format: seqid, source, type, start, end, score, strand, phase, attributes |
| **Gene** | A region encoding a functional product (protein or RNA) |
| **Exon** | The portion of a gene that is present in the mature mRNA |
| **CDS** | Coding Sequence — the exon region translated into protein |
| **mRNA** | Messenger RNA transcript connecting gene to its exons |
| **Strand** | + (forward) or - (reverse complement) |
| **Attributes** | Key=Value pairs (ID, Name, Parent) that link features hierarchically |

## GFF3 Format Overview

```
##gff-version 3
chr1    source  gene    1000    5000    .    +    .    ID=gene01;Name=BRCA1
chr1    source  mRNA    1000    5000    .    +    .    ID=mrna01;Parent=gene01
chr1    source  exon    1000    1200    .    +    .    ID=exon01;Parent=mrna01
chr1    source  CDS     1000    1200    .    +    0    ID=cds01;Parent=mrna01
```

9 tab-separated columns: seqid, source, type, start, end, score, strand, phase, attributes.

## Files

```
02_genome_annotation_parser/
├── README.md                      # This file
├── src/
│   └── parser.py                  # Main parsing and analysis script
├── data/
│   └── sample_annotation.gff3     # Sample GFF3 with ~20 genes
└── output/                        # Results written here
    ├── annotation_report.txt      # Text summary report
    └── gene_summary.csv           # Per-gene statistics table
```

## How to Run

From inside the `semester-2/` folder:

| Windows (Command Prompt) | Linux / Mac (Terminal) |
|--------------------------|------------------------|
| `cd 02_genome_annotation_parser` | `cd 02_genome_annotation_parser` |
| `python src\parser.py` | `python3 src/parser.py` |

No external libraries required — uses only Python 3 standard library.

## Expected Output

1. **annotation_report.txt** — Full text report with:
   - Overall genome statistics (total genes, exons, CDS features)
   - Average gene length, exon count per gene
   - Longest and shortest genes
   - Feature distribution by chromosome
   - Feature type frequency table
2. **gene_summary.csv** — Per-gene table: gene_id, name, chromosome, start, end, length, strand, exon_count, cds_count

Example report snippet:
```
=== Genome Annotation Summary ===
Total genes: 20
Total exons: 78
Total CDS:   65
Average gene length: 4,520 bp
Average exons per gene: 3.9
Longest gene:  TP53 (chr2, 12,450 bp)
Shortest gene: SHH  (chr3, 1,230 bp)
```

## Skills Demonstrated

- Parsing structured bioinformatics file formats (GFF3)
- Hierarchical data modelling (gene -> mRNA -> exon/CDS)
- Statistical summarisation of genomic features
- Grouping and aggregation by chromosome
- Clean, well-documented Python 3 with type hints
- File I/O and report generation
