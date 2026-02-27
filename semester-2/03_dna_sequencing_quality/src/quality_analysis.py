#!/usr/bin/env python3
"""
DNA Sequencing Quality Analysis

This script performs quality control analysis on FASTQ sequencing data,
similar in concept to the widely-used FastQC tool. It reads a FASTQ file,
decodes Phred quality scores, computes per-read and per-position statistics,
filters reads by quality, and generates a comprehensive report.

FASTQ format (4 lines per record):
    Line 1: @read_id description
    Line 2: nucleotide sequence (A, T, G, C, N)
    Line 3: + (separator)
    Line 4: quality scores as ASCII characters (Phred+33 encoding)

Phred+33 encoding:
    Quality score Q = ord(character) - 33
    Q30 = 99.9% accuracy, Q20 = 99% accuracy, Q10 = 90% accuracy

Usage:
    python src/quality_analysis.py

Author: Sabiha | Semester 2 Bioinformatics Portfolio
"""

import csv
import math
import os
import sys
from typing import Dict, List, Optional, Tuple


# ---------------------------------------------------------------------------
# Data model
# ---------------------------------------------------------------------------

class FastqRead:
    """Represents a single FASTQ read with sequence and quality data."""

    def __init__(self, read_id: str, sequence: str, quality_string: str) -> None:
        self.read_id = read_id
        self.sequence = sequence.upper()
        self.quality_string = quality_string
        self.quality_scores: List[int] = self._decode_quality()

    def _decode_quality(self) -> List[int]:
        """Decode Phred+33 ASCII quality string to numeric scores."""
        return [ord(ch) - 33 for ch in self.quality_string]

    @property
    def length(self) -> int:
        return len(self.sequence)

    @property
    def mean_quality(self) -> float:
        """Average Phred quality score across the read."""
        if not self.quality_scores:
            return 0.0
        return sum(self.quality_scores) / len(self.quality_scores)

    @property
    def gc_content(self) -> float:
        """Fraction of G + C bases in the sequence (0.0 to 1.0)."""
        if self.length == 0:
            return 0.0
        gc = sum(1 for b in self.sequence if b in ("G", "C"))
        return gc / self.length

    @property
    def n_count(self) -> int:
        """Number of ambiguous (N) bases."""
        return sum(1 for b in self.sequence if b == "N")

    @property
    def n_fraction(self) -> float:
        """Fraction of N bases."""
        return self.n_count / self.length if self.length > 0 else 0.0

    def base_counts(self) -> Dict[str, int]:
        """Count occurrences of each base."""
        counts: Dict[str, int] = {"A": 0, "T": 0, "G": 0, "C": 0, "N": 0}
        for b in self.sequence:
            if b in counts:
                counts[b] += 1
            else:
                counts["N"] += 1  # treat any unknown as N
        return counts


# ---------------------------------------------------------------------------
# FASTQ Parser
# ---------------------------------------------------------------------------

def parse_fastq(filepath: str) -> List[FastqRead]:
    """Parse a FASTQ file and return a list of FastqRead objects.

    FASTQ uses a strict 4-line-per-record format:
        Line 1: @identifier
        Line 2: sequence
        Line 3: + (separator, may repeat identifier)
        Line 4: quality string (same length as sequence)
    """
    reads: List[FastqRead] = []
    line_num = 0

    with open(filepath) as fh:
        while True:
            # Line 1 — header
            header = fh.readline().rstrip("\n")
            if not header:
                break  # EOF
            line_num += 1

            if not header.startswith("@"):
                print(f"  WARNING: expected '@' on line {line_num}, got: {header[:30]}...")
                continue

            read_id = header[1:].split()[0]  # strip @ and take first token

            # Line 2 — sequence
            sequence = fh.readline().rstrip("\n")
            line_num += 1

            # Line 3 — separator
            separator = fh.readline().rstrip("\n")
            line_num += 1
            if not separator.startswith("+"):
                print(f"  WARNING: expected '+' separator on line {line_num}.")

            # Line 4 — quality
            quality = fh.readline().rstrip("\n")
            line_num += 1

            if len(sequence) != len(quality):
                print(
                    f"  WARNING: read {read_id} has mismatched sequence ({len(sequence)}) "
                    f"and quality ({len(quality)}) lengths."
                )
                # Pad or truncate quality to match
                quality = quality[:len(sequence)].ljust(len(sequence), "!")

            reads.append(FastqRead(read_id, sequence, quality))

    return reads


# ---------------------------------------------------------------------------
# Statistics helpers
# ---------------------------------------------------------------------------

def median(values: List[float]) -> float:
    """Compute the median of a sorted list of values."""
    n = len(values)
    if n == 0:
        return 0.0
    s = sorted(values)
    mid = n // 2
    if n % 2 == 0:
        return (s[mid - 1] + s[mid]) / 2.0
    return float(s[mid])


def quartile(values: List[float], q: float) -> float:
    """Compute the q-th quartile (0 <= q <= 1) using linear interpolation."""
    if not values:
        return 0.0
    s = sorted(values)
    n = len(s)
    pos = q * (n - 1)
    lo = int(pos)
    hi = min(lo + 1, n - 1)
    frac = pos - lo
    return s[lo] * (1 - frac) + s[hi] * frac


# ---------------------------------------------------------------------------
# Per-position quality analysis
# ---------------------------------------------------------------------------

def compute_per_position_quality(reads: List[FastqRead]) -> List[Dict]:
    """Compute quality statistics at each position across all reads.

    Returns a list of dicts, one per position, with keys:
        position, mean, min, max, q1, median, q3, count
    """
    if not reads:
        return []

    max_len = max(r.length for r in reads)
    position_stats: List[Dict] = []

    for pos in range(max_len):
        scores = [
            r.quality_scores[pos]
            for r in reads
            if pos < len(r.quality_scores)
        ]
        if not scores:
            continue

        position_stats.append({
            "position": pos + 1,  # 1-based
            "count": len(scores),
            "mean": round(sum(scores) / len(scores), 2),
            "min": min(scores),
            "max": max(scores),
            "q1": round(quartile([float(s) for s in scores], 0.25), 2),
            "median": round(median([float(s) for s in scores]), 2),
            "q3": round(quartile([float(s) for s in scores], 0.75), 2),
        })

    return position_stats


# ---------------------------------------------------------------------------
# Per-position base composition
# ---------------------------------------------------------------------------

def compute_base_composition(reads: List[FastqRead]) -> List[Dict]:
    """Compute per-position nucleotide frequency.

    Returns a list of dicts with keys: position, A, T, G, C, N, total.
    """
    if not reads:
        return []

    max_len = max(r.length for r in reads)
    composition: List[Dict] = []

    for pos in range(max_len):
        counts: Dict[str, int] = {"A": 0, "T": 0, "G": 0, "C": 0, "N": 0}
        total = 0
        for r in reads:
            if pos < r.length:
                base = r.sequence[pos]
                if base in counts:
                    counts[base] += 1
                else:
                    counts["N"] += 1
                total += 1

        row = {"position": pos + 1, "total": total}
        for base in ("A", "T", "G", "C", "N"):
            row[base] = counts[base]
            row[f"{base}_pct"] = round(100 * counts[base] / total, 1) if total > 0 else 0.0
        composition.append(row)

    return composition


# ---------------------------------------------------------------------------
# Quality filtering
# ---------------------------------------------------------------------------

def filter_reads(
    reads: List[FastqRead],
    min_mean_quality: float = 20.0,
    max_n_fraction: float = 0.05,
) -> Tuple[List[FastqRead], List[FastqRead]]:
    """Separate reads into passing and failing based on quality criteria.

    Args:
        reads: All reads.
        min_mean_quality: Minimum mean Phred score to pass.
        max_n_fraction: Maximum fraction of N bases to pass.

    Returns:
        (passing_reads, failing_reads)
    """
    passing: List[FastqRead] = []
    failing: List[FastqRead] = []

    for r in reads:
        if r.mean_quality >= min_mean_quality and r.n_fraction <= max_n_fraction:
            passing.append(r)
        else:
            failing.append(r)

    return passing, failing


# ---------------------------------------------------------------------------
# GC content distribution
# ---------------------------------------------------------------------------

def gc_content_distribution(reads: List[FastqRead], bins: int = 10) -> List[Dict]:
    """Bin GC content of reads into a histogram.

    Returns list of dicts with keys: bin_start, bin_end, count, percentage.
    """
    bin_width = 1.0 / bins
    histogram: List[Dict] = []

    for i in range(bins):
        lo = i * bin_width
        hi = lo + bin_width
        count = sum(1 for r in reads if lo <= r.gc_content < hi or (i == bins - 1 and r.gc_content == 1.0))
        histogram.append({
            "bin_start": round(lo * 100, 1),
            "bin_end": round(hi * 100, 1),
            "count": count,
            "percentage": round(100 * count / len(reads), 1) if reads else 0.0,
        })

    return histogram


# ---------------------------------------------------------------------------
# Output writers
# ---------------------------------------------------------------------------

def write_per_position_csv(pos_stats: List[Dict], filepath: str) -> None:
    """Write per-position quality statistics to CSV."""
    fieldnames = ["position", "count", "mean", "min", "max", "q1", "median", "q3"]
    with open(filepath, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for row in pos_stats:
            writer.writerow(row)
    print(f"  -> {filepath}")


def write_per_read_csv(
    reads: List[FastqRead],
    passing: List[FastqRead],
    filepath: str,
) -> None:
    """Write per-read statistics to CSV."""
    passing_ids = {r.read_id for r in passing}
    fieldnames = ["read_id", "length", "mean_quality", "gc_content", "n_count", "status"]
    with open(filepath, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for r in reads:
            writer.writerow({
                "read_id": r.read_id,
                "length": r.length,
                "mean_quality": round(r.mean_quality, 2),
                "gc_content": round(r.gc_content * 100, 1),
                "n_count": r.n_count,
                "status": "PASS" if r.read_id in passing_ids else "FAIL",
            })
    print(f"  -> {filepath}")


def write_filtered_fastq(reads: List[FastqRead], filepath: str) -> None:
    """Write passing reads back out in FASTQ format."""
    with open(filepath, "w") as fh:
        for r in reads:
            fh.write(f"@{r.read_id}\n")
            fh.write(f"{r.sequence}\n")
            fh.write("+\n")
            fh.write(f"{r.quality_string}\n")
    print(f"  -> {filepath}")


def write_quality_report(
    reads: List[FastqRead],
    passing: List[FastqRead],
    failing: List[FastqRead],
    pos_stats: List[Dict],
    gc_dist: List[Dict],
    base_comp: List[Dict],
    filepath: str,
) -> None:
    """Write a comprehensive human-readable quality report."""
    total = len(reads)
    pass_count = len(passing)
    fail_count = len(failing)
    pass_pct = 100 * pass_count / total if total > 0 else 0.0

    avg_length = sum(r.length for r in reads) / total if total else 0
    avg_quality = sum(r.mean_quality for r in reads) / total if total else 0
    min_quality = min(r.mean_quality for r in reads) if reads else 0
    max_quality = max(r.mean_quality for r in reads) if reads else 0

    avg_gc = sum(r.gc_content for r in reads) / total * 100 if total else 0
    total_n = sum(r.n_count for r in reads)
    reads_with_n = sum(1 for r in reads if r.n_count > 0)

    # Quality score distribution buckets
    q_buckets = {"Q >= 30 (excellent)": 0, "Q 20-29 (good)": 0, "Q 10-19 (mediocre)": 0, "Q < 10 (poor)": 0}
    for r in reads:
        mq = r.mean_quality
        if mq >= 30:
            q_buckets["Q >= 30 (excellent)"] += 1
        elif mq >= 20:
            q_buckets["Q 20-29 (good)"] += 1
        elif mq >= 10:
            q_buckets["Q 10-19 (mediocre)"] += 1
        else:
            q_buckets["Q < 10 (poor)"] += 1

    # Overall base counts
    total_bases: Dict[str, int] = {"A": 0, "T": 0, "G": 0, "C": 0, "N": 0}
    for r in reads:
        for base, count in r.base_counts().items():
            total_bases[base] = total_bases.get(base, 0) + count
    total_base_count = sum(total_bases.values())

    lines: List[str] = []
    lines.append("=" * 65)
    lines.append("  DNA Sequencing Quality Analysis Report")
    lines.append("=" * 65)
    lines.append("")

    lines.append("-" * 65)
    lines.append("BASIC STATISTICS")
    lines.append("-" * 65)
    lines.append(f"  Total reads analyzed     : {total}")
    lines.append(f"  Average read length      : {avg_length:.0f} bp")
    lines.append(f"  Total bases              : {total_base_count:,}")
    lines.append(f"  Average quality score    : {avg_quality:.1f}")
    lines.append(f"  Min mean quality (read)  : {min_quality:.1f}")
    lines.append(f"  Max mean quality (read)  : {max_quality:.1f}")
    lines.append(f"  Mean GC content          : {avg_gc:.1f}%")
    lines.append(f"  Reads with N bases       : {reads_with_n} ({100*reads_with_n/total:.1f}%)")
    lines.append(f"  Total N bases            : {total_n}")
    lines.append("")

    lines.append("-" * 65)
    lines.append("QUALITY FILTERING RESULTS")
    lines.append("-" * 65)
    lines.append(f"  Filter criteria          : mean Q >= 20 and N fraction <= 5%")
    lines.append(f"  Reads passing filter     : {pass_count} ({pass_pct:.1f}%)")
    lines.append(f"  Reads failing filter     : {fail_count} ({100-pass_pct:.1f}%)")
    lines.append("")

    lines.append("-" * 65)
    lines.append("QUALITY SCORE DISTRIBUTION")
    lines.append("-" * 65)
    for label, count in q_buckets.items():
        bar = "#" * count
        pct = 100 * count / total if total > 0 else 0
        lines.append(f"  {label:<25} : {count:>4}  ({pct:5.1f}%)  {bar}")
    lines.append("")

    lines.append("-" * 65)
    lines.append("BASE COMPOSITION (overall)")
    lines.append("-" * 65)
    for base in ("A", "T", "G", "C", "N"):
        pct = 100 * total_bases[base] / total_base_count if total_base_count > 0 else 0
        lines.append(f"  {base} : {total_bases[base]:>8,}  ({pct:5.1f}%)")
    lines.append("")

    lines.append("-" * 65)
    lines.append("GC CONTENT DISTRIBUTION")
    lines.append("-" * 65)
    lines.append(f"  {'GC Range':<15} {'Reads':>6} {'Pct':>7}  {'Histogram'}")
    lines.append("  " + "-" * 50)
    for bucket in gc_dist:
        bar = "#" * bucket["count"]
        lines.append(
            f"  {bucket['bin_start']:>5.0f}-{bucket['bin_end']:>4.0f}%"
            f"  {bucket['count']:>8}"
            f"  {bucket['percentage']:>6.1f}%  {bar}"
        )
    lines.append("")

    lines.append("-" * 65)
    lines.append("PER-POSITION QUALITY PROFILE (first 20 and last 5 positions)")
    lines.append("-" * 65)
    lines.append(f"  {'Pos':>4}  {'Mean':>6}  {'Min':>4}  {'Q1':>6}  {'Med':>6}  {'Q3':>6}  {'Max':>4}")
    lines.append("  " + "-" * 45)

    # Show first 20 positions
    show_positions = pos_stats[:20]
    if len(pos_stats) > 25:
        show_positions += [None]  # placeholder for "..."
        show_positions += pos_stats[-5:]
    else:
        show_positions = pos_stats

    for ps in show_positions:
        if ps is None:
            lines.append("  " + " " * 4 + "  ...")
            continue
        lines.append(
            f"  {ps['position']:>4}  {ps['mean']:>6.1f}  {ps['min']:>4}  "
            f"{ps['q1']:>6.1f}  {ps['median']:>6.1f}  {ps['q3']:>6.1f}  {ps['max']:>4}"
        )
    lines.append("")

    # Quality trend
    if pos_stats:
        first5_mean = sum(p["mean"] for p in pos_stats[:5]) / min(5, len(pos_stats))
        last5_mean = sum(p["mean"] for p in pos_stats[-5:]) / min(5, len(pos_stats))
        lines.append(f"  Average quality (first 5 positions)  : {first5_mean:.1f}")
        lines.append(f"  Average quality (last 5 positions)   : {last5_mean:.1f}")
        if last5_mean < first5_mean * 0.7:
            lines.append("  NOTE: Significant quality drop at read ends detected.")
            lines.append("        Consider trimming the last bases.")
        lines.append("")

    # Failing reads detail
    if failing:
        lines.append("-" * 65)
        lines.append("FAILING READS DETAIL")
        lines.append("-" * 65)
        lines.append(f"  {'Read ID':<15} {'Mean Q':>7} {'Length':>7} {'N count':>8} {'Reason'}")
        lines.append("  " + "-" * 55)
        for r in failing:
            reasons = []
            if r.mean_quality < 20:
                reasons.append(f"low quality ({r.mean_quality:.1f})")
            if r.n_fraction > 0.05:
                reasons.append(f"high N ({r.n_fraction*100:.1f}%)")
            lines.append(
                f"  {r.read_id:<15} {r.mean_quality:>7.1f} {r.length:>7} "
                f"{r.n_count:>8} {', '.join(reasons)}"
            )
        lines.append("")

    lines.append("=" * 65)
    lines.append("  PHRED SCORE REFERENCE")
    lines.append("=" * 65)
    lines.append("  Q10  = 1 in 10 error     (90.0% accuracy)")
    lines.append("  Q20  = 1 in 100 error     (99.0% accuracy)")
    lines.append("  Q30  = 1 in 1,000 error   (99.9% accuracy)")
    lines.append("  Q40  = 1 in 10,000 error  (99.99% accuracy)")
    lines.append("")
    lines.append("=" * 65)
    lines.append("  End of Report")
    lines.append("=" * 65)

    report = "\n".join(lines) + "\n"
    with open(filepath, "w") as fh:
        fh.write(report)
    print(f"  -> {filepath}")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    """Entry point for the DNA sequencing quality analysis pipeline."""
    script_dir = os.path.dirname(os.path.abspath(__file__))
    project_dir = os.path.dirname(script_dir)

    fastq_file = os.path.join(project_dir, "data", "sample_reads.fastq")
    output_dir = os.path.join(project_dir, "output")
    os.makedirs(output_dir, exist_ok=True)

    print("=" * 65)
    print("  DNA Sequencing Quality Analysis")
    print("=" * 65)

    # Step 1 — Parse FASTQ
    print("\n[1/5] Parsing FASTQ file ...")
    reads = parse_fastq(fastq_file)
    print(f"  Loaded {len(reads)} reads.")

    if not reads:
        print("  ERROR: No reads found. Exiting.")
        sys.exit(1)

    lengths = [r.length for r in reads]
    print(f"  Read lengths: min={min(lengths)}, max={max(lengths)}, "
          f"avg={sum(lengths)/len(lengths):.0f}")

    # Step 2 — Per-position quality
    print("\n[2/5] Computing per-position quality statistics ...")
    pos_stats = compute_per_position_quality(reads)
    print(f"  Computed stats for {len(pos_stats)} positions.")

    # Step 3 — Base composition
    print("\n[3/5] Computing base composition ...")
    base_comp = compute_base_composition(reads)

    # Step 4 — Quality filtering
    print("\n[4/5] Filtering reads (mean Q >= 20, N fraction <= 5%) ...")
    passing, failing = filter_reads(reads, min_mean_quality=20.0, max_n_fraction=0.05)
    print(f"  Passing: {len(passing)}  |  Failing: {len(failing)}")

    # GC content distribution
    gc_dist = gc_content_distribution(reads, bins=10)

    # Step 5 — Write outputs
    print("\n[5/5] Writing output files ...")
    write_per_position_csv(
        pos_stats,
        os.path.join(output_dir, "per_position_quality.csv"),
    )
    write_per_read_csv(
        reads, passing,
        os.path.join(output_dir, "per_read_stats.csv"),
    )
    write_filtered_fastq(
        passing,
        os.path.join(output_dir, "filtered_reads.fastq"),
    )
    write_quality_report(
        reads, passing, failing, pos_stats, gc_dist, base_comp,
        os.path.join(output_dir, "quality_report.txt"),
    )

    # Quick summary
    avg_q = sum(r.mean_quality for r in reads) / len(reads)
    avg_gc = sum(r.gc_content for r in reads) / len(reads) * 100
    print(f"\n  Summary: {len(reads)} reads, avg Q={avg_q:.1f}, "
          f"avg GC={avg_gc:.1f}%, {len(passing)} passed filter")
    print("\nDone. Check the output/ directory for results.\n")


if __name__ == "__main__":
    main()
