# Section 6: Data Structures & Algorithmic Thinking (Problems 86–95)

**Problems:** 86–95 | **Difficulty:** Intermediate | **Course:** Programming with Python (CBS24DE602)

---

## Why This Section

Makes your code 10x faster.

This is not hyperbole. When you start working with real genomic data — human genome is 3 billion base pairs, a single RNA-Seq experiment can produce 50 million reads — the difference between a naive Python loop and an efficient algorithm can be the difference between a program that runs in 2 seconds and one that runs for 8 hours.

Beyond performance, this section teaches you to think algorithmically — a skill that interviewers specifically test. When an interviewer gives you a coding problem, they are not just checking if you can write code; they are checking if you think about the right data structure before writing a single line.

---

## Course Connection

**Programming with Python (CBS24DE602)** — 4 credits, HIGH priority

The algorithm and data structures component of this course covers exactly what this section practices:
- Choosing the right data structure for the problem
- Understanding time complexity (Big O notation) at a conceptual level
- Writing efficient Python using built-in data structures and generator patterns

---

## Key Concepts

**Hash Maps (Python dictionaries)**
A dictionary lookup is O(1) — constant time regardless of how many entries are in the dictionary. This makes dicts the right tool whenever you need to look up values repeatedly (e.g., checking if a k-mer has been seen before in a genome index).

Compare: checking if a k-mer is in a list is O(n) — you have to scan the entire list. With a genome of millions of k-mers, this is catastrophic for performance.

**Generators**
A generator is a function that uses `yield` instead of `return`. It produces one item at a time and only uses memory for that one item. For a 2 GB FASTQ file, a generator reads and processes one read at a time without loading the whole file into RAM. Always use generators for large file parsing.

```python
def fasta_reader(filepath):
    with open(filepath) as f:
        header, seq = None, []
        for line in f:
            if line.startswith(">"):
                if header:
                    yield header, "".join(seq)
                header, seq = line.strip(), []
            else:
                seq.append(line.strip())
        if header:
            yield header, "".join(seq)
```

**Sliding Window**
A sliding window moves across a sequence one position at a time, computing some statistic for the window. Used for GC content in regions, finding repetitive elements, quality trimming, and coverage analysis. An efficient sliding window updates its result by subtracting the leaving element and adding the entering element — O(1) per step rather than O(k) per step.

**Time Complexity — What You Need to Know**
| Complexity | Meaning | Example |
|---|---|---|
| O(1) | Constant — size does not matter | Dictionary lookup |
| O(n) | Linear — proportional to input size | Reading a file |
| O(n log n) | Log-linear — efficient sorting | Python's sorted() |
| O(n²) | Quadratic — dangerous for large inputs | Naive pairwise comparison |
| O(2^n) | Exponential — avoid at all costs | Brute force alignment |

For genomics, O(n²) is often too slow. Design for O(n) or O(n log n).

---

## Critical Problems

| Problem | Title | Why It Matters |
|---|---|---|
| **86** | Dictionary Lookups for Sequence Analysis | Replace linear search with O(1) hash map lookup — fundamental optimization |
| **87** | Genome Indexing with k-mers | Build a k-mer index for a genome; enables fast substring search |
| **88** | Sliding Window GC Content | Efficient sliding window — the algorithmic pattern used in dozens of genomics tools |

These three problems are the core of algorithmic thinking for bioinformatics. Do them before the others.

---

## All 10 Problems

| # | Problem Title | One-line Description |
|---|---|---|
| 86 | Dictionary Lookups for Sequence Analysis | Use a dict to count k-mer frequencies in O(n) instead of O(n²) |
| 87 | Genome Indexing with k-mers | Build an index mapping each k-mer to its positions in a genome for fast lookup |
| 88 | Sliding Window GC Content | Compute GC content in a window across a long sequence using an efficient update rule |
| 89 | Binary Search on Sorted Positions | Given sorted genomic coordinates, find overlapping regions using binary search |
| 90 | Stack for Bracket / Structure Parsing | Use a stack to validate and parse nested structures (e.g., RNA secondary structure dot-bracket notation) |
| 91 | Priority Queue for Read Assembly | Use a heap/priority queue to merge sorted read sequences during assembly |
| 92 | Graph Representation of a Genome | Represent a genome assembly overlap graph as an adjacency list |
| 93 | Suffix Array Construction | Build a suffix array for a sequence (used in modern aligners like BWA) |
| 94 | Trie for Primer Search | Build a trie data structure to efficiently search for multiple primer sequences simultaneously |
| 95 | Memory-Efficient File Streaming | Rewrite a naive file-loading function to use a generator for constant memory usage |

---

## Tips

- Before solving each problem, ask: "What is the time complexity of the naive approach? What data structure can reduce it?"
- Problems 86–88 are the most immediately useful. After them, prioritize 89 and 95.
- Problem 92 (genome graph) previews how genome assemblers like SPAdes represent the assembly problem — relevant if you continue into computational genomics.
- Problem 93 (suffix array) is a glimpse into how modern aligners achieve fast mapping. You do not need to implement it from scratch in production, but understanding the concept is valuable.
- When in doubt about performance, use Python's `timeit` module to measure how fast your solution actually runs.
