# Python Reference — Bioinformatics MSc

A practical cheat sheet. Not a tutorial — look things up as you need them.

---

## 1. The Absolute Basics

### Variables and Types

```python
# str — sequences, gene names, identifiers
gene = "BRCA1"
sequence = "ATGCGATCGATCG"

# int — counts, positions (always 0-based in Python!)
read_count = 4200
start_position = 142

# float — expression values, p-values, GC content
gc_content = 0.52
p_value = 0.003

# bool — True/False, often from comparisons
is_coding = True
is_significant = p_value < 0.05   # True

# list — ordered, changeable, allows duplicates
chromosomes = ["chr1", "chr2", "chrX", "chrY"]
exon_lengths = [120, 340, 89, 512]

# dict — key-value pairs, fast lookup
gene_info = {"name": "BRCA1", "chrom": "chr17", "strand": "+"}

# tuple — ordered, immutable (can't change after creation)
coordinate = (17, 41196312, 41277500)  # (chrom_num, start, end)

# set — unique values only, unordered
unique_transcription_factors = {"SP1", "GATA1", "SP1", "TP53"}
# {"SP1", "GATA1", "TP53"}  — duplicate removed
```

### Useful Introspection

```python
type(sequence)      # <class 'str'>
type(read_count)    # <class 'int'>
len(sequence)       # 13
len(gene_info)      # 3  (number of keys)
```

### f-strings (use these everywhere)

```python
gene = "TP53"
chrom = "chr17"
length = 19149

print(f"Gene {gene} is on {chrom}, length {length} bp")
# Gene TP53 is on chr17, length 19149 bp

gc = 0.5234
print(f"GC content: {gc:.2f}")   # GC content: 0.52
print(f"GC content: {gc:.1%}")   # GC content: 52.3%

# Expressions inside braces
exons = [120, 340, 89]
print(f"Total exon length: {sum(exons)} bp")
```

---

## 2. Strings (crucial for sequences)

### Indexing and Slicing

```python
seq = "ATGCGATCG"
#      012345678   (positive indices)
#      -9-8....-1  (negative indices from end)

seq[0]      # "A"      first base
seq[-1]     # "G"      last base
seq[1:4]    # "TGC"    positions 1,2,3 (stop index excluded)
seq[:3]     # "ATG"    first 3 bases (start codon!)
seq[6:]     # "TCG"    from position 6 to end
seq[::3]    # "AGC"    every 3rd base
seq[::-1]   # "GCTAGCGTA"  reverse (not complement)
```

### Essential String Methods

```python
seq = "atgcgatcgatcg"

seq.upper()                    # "ATGCGATCGATCG"
seq.lower()                    # "atgcgatcgatcg"
seq.replace("T", "U")          # "AUGCGAUCGAUCG"  DNA -> RNA
seq.count("AT")                # 2
seq.find("CGA")                # 3  (index of first occurrence, -1 if not found)
seq.startswith("ATG")          # True  (has start codon)
seq.endswith("TAG")            # False (not a stop codon)

# split and join
line = "ENSG00000139618\tBRCA2\tchr13"
fields = line.split("\t")      # ["ENSG00000139618", "BRCA2", "chr13"]
fields[1]                      # "BRCA2"

bases = ["A", "T", "G", "C"]
"".join(bases)                 # "ATGC"
", ".join(bases)               # "A, T, G, C"

# in operator
if "ATG" in seq:
    print("Start codon found")

if seq.upper().startswith("ATG") and seq.upper().endswith("TGA"):
    print("Complete ORF detected")
```

### String Formatting

```python
gene, tpm, padj = "MYC", 145.3, 0.00021

# f-string (preferred)
print(f"{gene}\t{tpm:.2f}\t{padj:.4e}")
# MYC    145.30  2.1000e-04

# Padding for aligned output
print(f"{gene:<10} {tpm:>10.2f}")
# MYC          145.30
```

---

## 3. Lists

### Creating and Accessing

```python
genes = ["BRCA1", "TP53", "MYC", "EGFR"]
genes[0]        # "BRCA1"
genes[-1]       # "EGFR"
genes[1:3]      # ["TP53", "MYC"]
len(genes)      # 4
```

### Modifying Lists

```python
de_genes = ["BRCA1", "TP53"]

de_genes.append("MYC")             # add one item to end
de_genes.extend(["EGFR", "CDK2"])  # add multiple items
de_genes.remove("TP53")            # remove by value (error if not found)
last = de_genes.pop()              # remove and return last item
de_genes.sort()                    # sort in-place (alphabetical for strings)
de_genes.reverse()                 # reverse in-place

# Non-mutating alternatives
sorted_genes = sorted(de_genes)                      # returns new list
sorted_by_len = sorted(de_genes, key=len)            # sort by length
sorted_by_len = sorted(de_genes, key=len, reverse=True)
```

### List Comprehensions

```python
sequences = ["ATGCTA", "gcatcg", "TTAGCC", "atgccc"]

# Uppercase all sequences
upper_seqs = [s.upper() for s in sequences]

# Filter only sequences starting with ATG
atg_seqs = [s.upper() for s in sequences if s.upper().startswith("ATG")]

# Compute GC content for each
def gc(seq):
    s = seq.upper()
    return (s.count("G") + s.count("C")) / len(s)

gc_values = [gc(s) for s in sequences]

# All in one: GC content only for long sequences
gc_long = [gc(s) for s in sequences if len(s) > 5]
```

### enumerate() and zip()

```python
genes = ["BRCA1", "TP53", "MYC"]

# enumerate: get index and value together
for i, gene in enumerate(genes):
    print(f"{i}: {gene}")
# 0: BRCA1
# 1: TP53
# 2: MYC

# zip: iterate two lists together
log2fc = [2.1, -1.8, 3.4]
for gene, fc in zip(genes, log2fc):
    print(f"{gene}: {fc:+.1f}")
# BRCA1: +2.1
# TP53: -1.8
# MYC: +3.4
```

---

## 4. Dictionaries

### Creating and Accessing

```python
gene = {
    "name": "BRCA1",
    "chrom": "chr17",
    "start": 41196312,
    "end": 41277500,
    "strand": "+"
}

gene["name"]                    # "BRCA1"
gene["start"]                   # 41196312
gene.get("biotype", "unknown")  # "unknown"  — safe, no KeyError
```

### Modifying and Iterating

```python
gene["biotype"] = "protein_coding"  # add/update key

gene.keys()     # dict_keys(["name", "chrom", ...])
gene.values()   # dict_values(["BRCA1", "chr17", ...])
gene.items()    # dict_items([("name", "BRCA1"), ...])

for key, value in gene.items():
    print(f"{key}: {value}")

# Check existence
"strand" in gene   # True
```

### Dictionary Comprehensions

```python
genes = ["BRCA1", "TP53", "MYC"]
lengths = [81189, 19149, 4986]

# Build dict from two lists
gene_length = {g: l for g, l in zip(genes, lengths)}
# {"BRCA1": 81189, "TP53": 19149, "MYC": 4986}

# Filter: only genes > 10 kb
long_genes = {g: l for g, l in gene_length.items() if l > 10000}
```

### Nested Dicts

```python
annotation = {
    "BRCA1": {"chrom": "chr17", "strand": "+", "length": 81189},
    "TP53":  {"chrom": "chr17", "strand": "-", "length": 19149},
}

annotation["BRCA1"]["strand"]   # "+"
annotation["TP53"]["length"]    # 19149
```

### Codon Table Example

```python
codon_table = {
    "TTT": "Phe", "TTC": "Phe",
    "TTA": "Leu", "TTG": "Leu",
    "ATG": "Met",  # start codon
    "TAA": "Stop", "TAG": "Stop", "TGA": "Stop",
}

codon = "ATG"
print(codon_table.get(codon, "Unknown"))   # "Met"

# Translate a sequence (simplified, assumes clean ORF)
def translate(seq):
    return [codon_table.get(seq[i:i+3], "?") for i in range(0, len(seq)-2, 3)]

translate("ATGTTTTAGGCA")   # ["Met", "Phe", "Stop", "?"]
```

### Nucleotide Count Example

```python
from collections import Counter

seq = "ATGCGATCGATCGATCG"
counts = Counter(seq)
# Counter({"G": 5, "T": 4, "A": 3, "C": 5})

counts["G"]   # 5
```

---

## 5. File I/O (essential for bioinformatics)

### Reading Files

```python
# Read entire file as a string
with open("genome.fa") as f:
    content = f.read()

# Read all lines into a list
with open("genes.txt") as f:
    lines = f.readlines()   # includes "\n" at end of each line

# Read line by line (memory-efficient for large files)
with open("variants.vcf") as f:
    for line in f:
        line = line.strip()   # remove newline
        if line.startswith("#"):
            continue          # skip header/comment lines
        print(line)
```

### Writing Files

```python
results = [("BRCA1", 2.1, 0.001), ("TP53", -1.5, 0.04)]

with open("de_results.tsv", "w") as f:
    f.write("gene\tlog2fc\tpadj\n")   # header
    for gene, lfc, padj in results:
        f.write(f"{gene}\t{lfc}\t{padj}\n")
```

### Reading a FASTA File

```python
def read_fasta(filepath):
    """Return dict of {header: sequence} from a FASTA file."""
    sequences = {}
    header = None
    seq_parts = []

    with open(filepath) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if header:
                    sequences[header] = "".join(seq_parts)
                header = line[1:]   # remove ">"
                seq_parts = []
            else:
                seq_parts.append(line)

    if header:
        sequences[header] = "".join(seq_parts)

    return sequences

seqs = read_fasta("sequences.fa")
seqs["BRCA1_exon1"]   # "ATGCGAT..."
```

### Reading CSV Files

```python
import csv

# Basic CSV
with open("expression.csv") as f:
    reader = csv.DictReader(f)   # first row becomes column names
    for row in reader:
        gene = row["gene"]
        tpm = float(row["TPM"])
        if tpm > 10:
            print(f"{gene}: {tpm:.1f}")

# TSV (tab-separated)
with open("expression.tsv") as f:
    reader = csv.DictReader(f, delimiter="\t")
    for row in reader:
        print(row["gene"], row["sample1"])
```

---

## 6. Functions

### Basic Definition

```python
def gc_content(sequence: str) -> float:
    """Calculate GC content of a DNA sequence.

    Args:
        sequence: DNA string (case-insensitive)

    Returns:
        GC fraction between 0 and 1
    """
    seq = sequence.upper()
    gc = seq.count("G") + seq.count("C")
    return gc / len(seq)

gc_content("ATGCGC")   # 0.6667
```

### Default Parameters

```python
def find_orfs(sequence: str, min_length: int = 100) -> list:
    """Find open reading frames above a minimum length."""
    orfs = []
    seq = sequence.upper()
    for i in range(len(seq) - 2):
        if seq[i:i+3] == "ATG":
            # simplified: just records start position
            orfs.append(i)
    return orfs
```

### *args for Variable Arguments

```python
def combine_sequences(*seqs: str) -> str:
    """Concatenate any number of sequences."""
    return "".join(seqs)

combine_sequences("ATG", "CGA", "TCA")   # "ATGCGATCA"
```

### Returning Multiple Values

```python
def sequence_stats(seq: str) -> tuple:
    """Return length and GC content."""
    length = len(seq)
    gc = (seq.upper().count("G") + seq.upper().count("C")) / length
    return length, gc

length, gc = sequence_stats("ATGCGC")
```

---

## 7. Control Flow

### if / elif / else

```python
def classify_gc(seq: str) -> str:
    gc = (seq.count("G") + seq.count("C")) / len(seq)
    if gc > 0.6:
        return "high GC"
    elif gc < 0.4:
        return "low GC"
    else:
        return "moderate GC"
```

### for Loops

```python
seq = "ATGCGATCGATCG"

# Iterate codons
for i in range(0, len(seq) - 2, 3):
    codon = seq[i:i+3]
    print(codon)

# Iterate with index
for i, base in enumerate(seq):
    if base == "N":
        print(f"Ambiguous base at position {i}")
```

### while Loops

```python
# Scan for start codon
seq = "NNNNATGCGATCG"
pos = 0
while pos < len(seq) - 2:
    if seq[pos:pos+3] == "ATG":
        print(f"Start codon at {pos}")
        break
    pos += 1
```

### break and continue

```python
genes = ["BRCA1", "TP53", "UNKNOWN", "MYC", "UNKNOWN"]

for gene in genes:
    if gene == "UNKNOWN":
        continue          # skip, go to next iteration
    print(f"Processing {gene}")

# Stop at first hit
for gene in genes:
    if gene == "TP53":
        print("Found it!")
        break
```

### try / except

```python
def safe_gc(seq: str) -> float:
    try:
        return (seq.count("G") + seq.count("C")) / len(seq)
    except ZeroDivisionError:
        return 0.0

# Reading files safely
try:
    with open("missing_file.fa") as f:
        data = f.read()
except FileNotFoundError:
    print("File not found — check your path")

# Parsing numbers from uncertain input
def parse_pvalue(s: str) -> float:
    try:
        return float(s)
    except ValueError:
        return float("nan")
```

---

## 8. Most Used Built-ins

```python
# Information
len("ATGCG")           # 5
type(0.05)             # <class 'float'>
print("hello")         # output
input("Enter gene: ")  # read from user (scripts only)

# Math
min([2.1, -1.8, 3.4])  # -1.8
max([2.1, -1.8, 3.4])  # 3.4
sum([100, 200, 50])     # 350
abs(-1.8)               # 1.8
round(0.5234, 2)        # 0.52

# Sequences
range(0, 12, 3)         # 0, 3, 6, 9  (start, stop, step)
sorted(["TP53", "BRCA1", "MYC"])         # ["BRCA1", "MYC", "TP53"]
list(reversed(["exon1", "exon2"]))       # ["exon2", "exon1"]
enumerate(["A", "T", "G"])               # (0,"A"), (1,"T"), (2,"G")
zip(["gene1","gene2"], [1.2, 3.4])       # pairs

# Type conversion
str(41196312)           # "41196312"
int("42")               # 42
float("0.05")           # 0.05
list("ATGC")            # ["A", "T", "G", "C"]
set(["A","T","A","G"])  # {"A", "T", "G"}  unique
dict([("A",1),("T",2)]) # {"A": 1, "T": 2}
```

---

## 9. Standard Library Modules

### os and os.path

```python
import os

os.getcwd()                            # current directory
os.listdir("data")                     # list files in data/ folder

# Build paths safely — always use os.path.join(), never hardcode slashes
# This works on Windows (\) and Mac/Linux (/) automatically
data_dir = "data"
filepath = os.path.join(data_dir, "results", "de_genes.tsv")
# Windows: "data\results\de_genes.tsv"   Mac/Linux: "data/results/de_genes.tsv"

os.path.exists(filepath)               # True/False
os.path.isfile(filepath)               # True if it's a file
os.path.basename(filepath)             # "de_genes.tsv"
os.path.dirname(filepath)              # "data/results"
os.path.splitext("seq.fa")             # ("seq", ".fa")

os.makedirs("output", exist_ok=True)   # create output/ folder if it doesn't exist
```

### math

```python
import math

math.log2(8)            # 3.0   — log2 fold change
math.log10(0.001)       # -3.0  — -log10(p-value)
math.sqrt(2)            # 1.414
math.ceil(3.1)          # 4
math.floor(3.9)         # 3
math.inf                # infinity (use as initial max)
```

### csv

```python
import csv

# Read TSV
with open("counts.tsv") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        print(row["gene"], row["sample_1"])

# Write CSV
with open("output.csv", "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["gene", "log2fc", "padj"])   # header
    writer.writerow(["BRCA1", 2.1, 0.001])
```

### collections.Counter and defaultdict

```python
from collections import Counter, defaultdict

# Counter: count anything
seq = "ATGCGATCGATCGATCG"
base_counts = Counter(seq)
# Counter({"G": 5, "T": 4, "A": 3, "C": 5})
base_counts.most_common(2)   # [("G", 5), ("C", 5)]

# defaultdict: dict that creates missing keys automatically
from collections import defaultdict

# Group genes by chromosome
genes_by_chrom = defaultdict(list)
data = [("BRCA1","chr17"), ("TP53","chr17"), ("MYC","chr8")]
for gene, chrom in data:
    genes_by_chrom[chrom].append(gene)
# {"chr17": ["BRCA1", "TP53"], "chr8": ["MYC"]}

# Count without KeyError
codon_counts = defaultdict(int)
seq = "ATGCGATGA"
for i in range(0, len(seq)-2, 3):
    codon_counts[seq[i:i+3]] += 1
```

### re (regex for sequence patterns)

```python
import re

seq = "AATGCGATGAAATGA"

# Find all start codons
positions = [m.start() for m in re.finditer("ATG", seq)]
# [1, 7, 12]

# Find with overlapping matches
positions = [m.start() for m in re.finditer("(?=ATG)", seq)]

# Stop codons (TAA or TAG or TGA)
stops = re.findall(r"T(AA|AG|GA)", seq)

# Extract accession numbers from FASTA header
header = ">NM_007294.4 Homo sapiens BRCA1 mRNA"
match = re.search(r"NM_\d+\.\d+", header)
if match:
    accession = match.group()   # "NM_007294.4"

# Validate sequence (only ACGT)
def is_valid_dna(seq: str) -> bool:
    return bool(re.fullmatch(r"[ACGT]+", seq.upper()))
```

### random (test data)

```python
import random

bases = ["A", "T", "G", "C"]
random_seq = "".join(random.choices(bases, k=100))

random.choice(["exon", "intron", "UTR"])  # pick one
random.shuffle(genes)                      # shuffle in-place
random.sample(genes, 10)                  # 10 random, no repeats
random.seed(42)                            # reproducible results
```

### gzip (compressed files)

```python
import gzip

# Read compressed FASTA/FASTQ
with gzip.open("reads.fastq.gz", "rt") as f:  # "rt" = read text
    for line in f:
        print(line.strip())

# Write compressed output
with gzip.open("results.tsv.gz", "wt") as f:
    f.write("gene\tcount\n")
    f.write("BRCA1\t245\n")
```

---

## 10. Common Bioinformatics Patterns

### Parse a FASTA File

```python
def read_fasta(filepath: str) -> dict:
    """Return {header: sequence} from a FASTA file."""
    sequences = {}
    header, parts = None, []
    with open(filepath) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header:
                    sequences[header] = "".join(parts)
                header = line[1:].split()[0]  # first word of header
                parts = []
            else:
                parts.append(line.upper())
    if header:
        sequences[header] = "".join(parts)
    return sequences

# Usage
seqs = read_fasta("proteins.fa")
for name, seq in seqs.items():
    print(f"{name}: {len(seq)} aa")
```

### Count Nucleotides with Counter

```python
from collections import Counter

def nucleotide_stats(seq: str) -> dict:
    seq = seq.upper()
    counts = Counter(seq)
    length = len(seq)
    gc = (counts["G"] + counts["C"]) / length
    return {
        "length": length,
        "A": counts["A"], "T": counts["T"],
        "G": counts["G"], "C": counts["C"],
        "gc_content": round(gc, 4),
    }

stats = nucleotide_stats("ATGCGATCGATCG")
print(f"GC: {stats['gc_content']:.1%}")
```

### Reverse Complement

```python
def reverse_complement(seq: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    complement = str.maketrans("ATGCatgc", "TACGtacg")
    return seq.translate(complement)[::-1]

reverse_complement("ATGCGA")   # "TCGCAT"
```

### Read a CSV Expression Matrix

```python
import csv

def load_expression(filepath: str) -> dict:
    """Load gene expression as {gene: {sample: value}}."""
    data = {}
    with open(filepath) as f:
        reader = csv.DictReader(f)
        samples = reader.fieldnames[1:]   # skip "gene" column
        for row in reader:
            gene = row["gene"]
            data[gene] = {s: float(row[s]) for s in samples}
    return data

expr = load_expression("counts_normalized.csv")
expr["BRCA1"]["sample_01"]   # 145.3
```

### Write Results to File

```python
def write_de_results(results: list, outpath: str) -> None:
    """Write DE results to a TSV file."""
    with open(outpath, "w") as f:
        f.write("gene\tlog2fc\tpadj\tsignificant\n")
        for gene, lfc, padj in results:
            sig = "yes" if padj < 0.05 and abs(lfc) > 1 else "no"
            f.write(f"{gene}\t{lfc:.4f}\t{padj:.4e}\t{sig}\n")

results = [("BRCA1", 2.14, 0.0003), ("TP53", -0.4, 0.21)]
write_de_results(results, "de_output.tsv")
```

### Filter a List of Variants

```python
# Assume each variant is a dict from a parsed VCF/TSV
variants = [
    {"gene": "BRCA1", "impact": "HIGH", "af": 0.001, "dp": 45},
    {"gene": "TP53",  "impact": "LOW",  "af": 0.3,   "dp": 20},
    {"gene": "MYC",   "impact": "HIGH", "af": 0.005,  "dp": 8},
]

# Keep HIGH impact, rare (AF < 0.01), sufficient depth (DP >= 10)
filtered = [
    v for v in variants
    if v["impact"] == "HIGH"
    and v["af"] < 0.01
    and v["dp"] >= 10
]

for v in filtered:
    print(f"{v['gene']}: AF={v['af']}, DP={v['dp']}")
# BRCA1: AF=0.001, DP=45
```

---

## 11. Common Mistakes to Avoid

### 0-Based Indexing

```python
seq = "ATGCGA"
#      012345

seq[1]      # "T"  — NOT the first base
seq[0]      # "A"  — first base
seq[0:3]    # "ATG" — positions 0, 1, 2 (stop is EXCLUDED)

# Biological position 142 -> Python index 141
python_index = 141
bio_position = python_index + 1
```

### String Immutability

```python
seq = "ATGCGA"

# WRONG — strings can't be changed in-place
seq[2] = "A"   # TypeError!

# RIGHT — create a new string
seq = seq[:2] + "A" + seq[3:]

# Or use replace()
seq = seq.replace("G", "A")   # replaces ALL occurrences
```

### Integer Division vs Float Division

```python
gc_count = 4
total = 10

# WRONG in Python 2 — fine in Python 3, but be aware:
gc_count / total         # 0.4  (correct in Python 3)

# If both are ints, you still get a float in Python 3
# But explicitly converting is clearer:
float(gc_count) / float(total)   # 0.4

# Floor division (integer result)
10 // 3    # 3   (use this when you want whole codons)
len(seq) // 3   # number of complete codons
```

### Mutable Default Arguments

```python
# WRONG — the list is shared across all calls!
def add_gene(gene, gene_list=[]):
    gene_list.append(gene)
    return gene_list

add_gene("BRCA1")   # ["BRCA1"]
add_gene("TP53")    # ["BRCA1", "TP53"]  — unexpected!

# RIGHT — use None as default
def add_gene(gene: str, gene_list: list = None) -> list:
    if gene_list is None:
        gene_list = []
    gene_list.append(gene)
    return gene_list
```

### Off-by-One in Sequences

```python
seq = "ATGCGA"   # length 6, indices 0-5

# Common mistake: missing last base
for i in range(len(seq) - 1):   # 0 to 4, misses index 5!
    print(seq[i])

# Correct
for base in seq:
    print(base)

# Codon iteration: use len(seq)-2 so last codon doesn't go out of bounds
for i in range(0, len(seq) - 2, 3):
    codon = seq[i:i+3]

# Check before slicing
if len(seq) >= 3:
    start_codon = seq[:3]
```

### Forgetting .strip() on File Lines

```python
with open("genes.txt") as f:
    for line in f:
        # WRONG — line includes "\n"
        gene = line   # "BRCA1\n"

        # RIGHT
        gene = line.strip()   # "BRCA1"
```

### Iterating While Modifying a List

```python
genes = ["BRCA1", "UNKNOWN", "TP53", "UNKNOWN"]

# WRONG — skips items
for gene in genes:
    if gene == "UNKNOWN":
        genes.remove(gene)

# RIGHT — filter into a new list
genes = [g for g in genes if g != "UNKNOWN"]
```

---

*Reference version: Python 3.10+. Tested patterns for bioinformatics workflows.*
