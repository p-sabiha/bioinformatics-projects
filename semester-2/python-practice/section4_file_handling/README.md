# Section 4: File Handling — FASTA / FASTQ / GFF (Problems 56–70)

**Problems:** 56–70 | **Difficulty:** Beginner-Intermediate | **Course:** Genomics & Transcriptomics Practicals + Python Practicals

---

## Why This Section

Real bioinformatics is 70% file parsing.

This is not an exaggeration. The moment you work on a real dataset — from a sequencer, from NCBI, from a collaborator — the first thing you will do is open a file and read it. The files will be in FASTA, FASTQ, GFF, GTF, or compressed `.gz` format. If you cannot parse these formats fluently, you cannot do any biology.

This section teaches you to read, write, filter, and manipulate the most common file formats in bioinformatics. It is also excellent Python practice — you will write real file parsers, use generators to handle large files efficiently, and work with compressed data.

---

## Course Connections

| Course | How This Section Helps |
|---|---|
| Genomics & Transcriptomics Practicals | Every practical exercise starts with a file — genome sequence, read data, or gene annotation |
| Programming with Python (CBS24DE602) | File I/O, exception handling, generators, working with libraries like `gzip` |

---

## File Formats Covered

### FASTA
The simplest sequence format. Used for reference genomes, protein sequences, and assembled contigs.

```
>sequence_id optional description
ATGCATGCATGCATGCATGC
ATGCATGCATGCATGC
```

- Header line starts with `>`
- Sequence can span multiple lines
- One file can contain thousands of sequences
- Most Python parsing: read lines, group by `>` headers

### FASTQ
Like FASTA but includes quality scores. This is the raw output format of every Illumina sequencer.

```
@read_id
ATGCATGCATGCATGCATGC
+
IIIIIIIIIIIIIIIIIIII
```

- 4 lines per read: header (`@`), sequence, `+` separator, quality scores
- Quality scores are ASCII-encoded Phred scores: `ord(char) - 33` gives the Phred quality
- Phred quality of 30 means 1 in 1000 chance of error (99.9% accuracy)
- FASTQ files can be gigabytes large — always use generators or streaming

### GFF / GTF
Gene Feature Format — stores genome annotation (where are the genes, exons, UTRs?).

```
chr1  HAVANA  gene  11869  14409  .  +  .  gene_id "ENSG00000223972"; gene_name "DDX11L1";
chr1  HAVANA  exon  11869  12227  .  +  .  gene_id "ENSG00000223972"; transcript_id "ENST00000456328";
```

- 9 tab-separated columns: seqname, source, feature, start, end, score, strand, frame, attributes
- GFF3 uses `=` in attributes; GTF uses ` ` and `;`
- Used to answer: "what genes are on chromosome 1?", "how many exons does gene X have?"

### Compressed `.gz` Files
Large bioinformatics files are almost always gzip-compressed. Use Python's `gzip` module:

```python
import gzip
with gzip.open("sequences.fastq.gz", "rt") as f:
    for line in f:
        process(line)
```

---

## Critical Problems — Do These Three Minimum

| Problem | Format | Why It Matters |
|---|---|---|
| **56** | FASTA Parser | FASTA is the universal sequence format — you will use this code in every project |
| **58** | FASTQ Parser + Quality Filter | Raw sequencing data always comes as FASTQ — parsing and filtering it is step 1 of any NGS pipeline |
| **62** | GFF/GTF Parser | Gene annotation is essential for interpreting sequencing results |

If you can solve these three problems, you can handle 80% of the files you will encounter in a real bioinformatics workflow.

---

## All 15 Problems

| # | Problem Title | One-line Description |
|---|---|---|
| 56 | Parse a FASTA File | Read a multi-sequence FASTA file; return a dict of {id: sequence} |
| 57 | Write a FASTA File | Given sequences in memory, write them to a properly formatted FASTA file |
| 58 | Parse a FASTQ File | Read a FASTQ file; return reads with their quality scores as Phred integers |
| 59 | Quality Filter FASTQ Reads | Remove reads with mean Phred quality below a threshold (e.g., Q < 20) |
| 60 | Trim Low-Quality Read Ends | Trim bases from the 3' end of reads until quality is above a threshold |
| 61 | FASTQ to FASTA Conversion | Strip quality information from FASTQ and output as FASTA |
| 62 | Parse a GFF/GTF File | Read a GFF3 or GTF file; extract all gene records with their coordinates |
| 63 | Count Features in GFF | Count the number of each feature type (gene, exon, CDS, UTR) in a GFF file |
| 64 | Extract Sequences Using GFF Coordinates | Given a GFF and a FASTA genome, extract the sequence for each annotated gene |
| 65 | Filter GFF by Chromosome | Extract all annotations for a specific chromosome from a GFF file |
| 66 | Parse Compressed FASTQ.gz | Read and parse a gzip-compressed FASTQ file without decompressing to disk |
| 67 | FASTA Sequence Statistics | For a multi-FASTA file, report length, GC content, and N50 of all sequences |
| 68 | N50 Calculation | Calculate the N50 statistic for an assembly (median assembly size weighted by contribution) |
| 69 | Merge FASTA Files | Combine multiple FASTA files; deduplicate by sequence ID |
| 70 | Generate a BED File from GFF | Convert GFF gene coordinates to BED format (0-based, tab-separated) |

---

## Tips

- Always use `with open(...)` for file handling — it ensures the file is closed properly even if an error occurs.
- For FASTQ files, never read the entire file into memory. Use a generator that yields one read at a time.
- GFF files can have comment lines starting with `#` — skip them in your parser.
- The GFF `start` coordinate is 1-based; BED format is 0-based. This off-by-one distinction causes real bugs — always check which convention you are working with.
- N50 (problem 68) is a key assembly quality metric. It is the sequence length at which 50% of the total assembly is contained in sequences of that length or longer. A higher N50 means a better assembly.
- For compressed files, always open with mode `"rt"` (read text) not `"rb"` (read bytes) unless you specifically need binary data.
