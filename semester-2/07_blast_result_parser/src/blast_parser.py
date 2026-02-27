#!/usr/bin/env python3
"""
BLAST Result Parser
===================
Parses BLAST tabular output (outfmt 6), filters by E-value and percent identity,
identifies best hits per query, calculates summary statistics, and generates
a formatted analysis report.

BLAST tabular format columns:
  qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore
"""

import argparse
import os
import sys
from dataclasses import dataclass, field
from typing import Optional
from statistics import mean, median


@dataclass
class BlastHit:
    """Represents a single BLAST hit from tabular output."""
    query_id: str
    subject_id: str
    pct_identity: float
    alignment_length: int
    mismatches: int
    gap_opens: int
    query_start: int
    query_end: int
    subject_start: int
    subject_end: int
    evalue: float
    bit_score: float

    @property
    def query_coverage(self) -> int:
        """Length of query region involved in the alignment."""
        return self.query_end - self.query_start + 1

    @property
    def subject_coverage(self) -> int:
        """Length of subject region involved in the alignment."""
        return self.subject_end - self.subject_start + 1

    def __str__(self) -> str:
        return (
            f"{self.subject_id:<35s} "
            f"Identity: {self.pct_identity:6.1f}%  "
            f"E-value: {self.evalue:.1e}  "
            f"Score: {self.bit_score:.1f}  "
            f"Length: {self.alignment_length}"
        )


@dataclass
class QueryGroup:
    """Groups all BLAST hits for a single query sequence."""
    query_id: str
    hits: list[BlastHit] = field(default_factory=list)

    @property
    def num_hits(self) -> int:
        return len(self.hits)

    @property
    def best_hit(self) -> Optional[BlastHit]:
        """Return the hit with the lowest E-value (best match)."""
        if not self.hits:
            return None
        return min(self.hits, key=lambda h: (h.evalue, -h.bit_score))

    @property
    def identities(self) -> list[float]:
        return [h.pct_identity for h in self.hits]

    @property
    def evalues(self) -> list[float]:
        return [h.evalue for h in self.hits]

    def sorted_by_evalue(self) -> list[BlastHit]:
        """Return hits sorted by E-value ascending (best first)."""
        return sorted(self.hits, key=lambda h: (h.evalue, -h.bit_score))


def parse_blast_line(line: str) -> Optional[BlastHit]:
    """Parse a single line of BLAST tabular output into a BlastHit object.

    Args:
        line: A tab-separated line from BLAST outfmt 6 output.

    Returns:
        A BlastHit object, or None if the line is invalid/comment.
    """
    line = line.strip()
    if not line or line.startswith("#"):
        return None

    fields = line.split("\t")
    if len(fields) < 12:
        print(f"  WARNING: Skipping malformed line ({len(fields)} fields): {line[:80]}",
              file=sys.stderr)
        return None

    try:
        return BlastHit(
            query_id=fields[0],
            subject_id=fields[1],
            pct_identity=float(fields[2]),
            alignment_length=int(fields[3]),
            mismatches=int(fields[4]),
            gap_opens=int(fields[5]),
            query_start=int(fields[6]),
            query_end=int(fields[7]),
            subject_start=int(fields[8]),
            subject_end=int(fields[9]),
            evalue=float(fields[10]),
            bit_score=float(fields[11]),
        )
    except (ValueError, IndexError) as exc:
        print(f"  WARNING: Could not parse line: {line[:80]} ({exc})", file=sys.stderr)
        return None


def parse_blast_file(filepath: str) -> list[BlastHit]:
    """Parse an entire BLAST tabular output file.

    Args:
        filepath: Path to the BLAST results file.

    Returns:
        List of BlastHit objects.
    """
    hits: list[BlastHit] = []

    with open(filepath, "r") as fh:
        for line_num, line in enumerate(fh, start=1):
            hit = parse_blast_line(line)
            if hit is not None:
                hits.append(hit)

    return hits


def filter_hits(
    hits: list[BlastHit],
    max_evalue: float = 1e-5,
    min_identity: float = 0.0,
) -> list[BlastHit]:
    """Filter BLAST hits by E-value and percent identity thresholds.

    Args:
        hits: List of BlastHit objects.
        max_evalue: Maximum E-value to keep (inclusive).
        min_identity: Minimum percent identity to keep (inclusive).

    Returns:
        Filtered list of BlastHit objects.
    """
    filtered: list[BlastHit] = []
    for hit in hits:
        if hit.evalue <= max_evalue and hit.pct_identity >= min_identity:
            filtered.append(hit)
    return filtered


def group_by_query(hits: list[BlastHit]) -> dict[str, QueryGroup]:
    """Group BLAST hits by their query sequence ID.

    Args:
        hits: List of BlastHit objects.

    Returns:
        Dictionary mapping query ID to QueryGroup.
    """
    groups: dict[str, QueryGroup] = {}
    for hit in hits:
        if hit.query_id not in groups:
            groups[hit.query_id] = QueryGroup(query_id=hit.query_id)
        groups[hit.query_id].hits.append(hit)
    return groups


def evalue_distribution(hits: list[BlastHit]) -> dict[str, int]:
    """Categorize hits into E-value bins.

    Args:
        hits: List of BlastHit objects.

    Returns:
        Dictionary mapping bin label to count.
    """
    bins: dict[str, int] = {
        "= 0 (perfect)": 0,
        "< 1e-100": 0,
        "< 1e-50": 0,
        "< 1e-10": 0,
        "< 1e-05": 0,
        "< 0.01": 0,
        ">= 0.01": 0,
    }

    for hit in hits:
        ev = hit.evalue
        if ev == 0.0:
            bins["= 0 (perfect)"] += 1
        elif ev < 1e-100:
            bins["< 1e-100"] += 1
        elif ev < 1e-50:
            bins["< 1e-50"] += 1
        elif ev < 1e-10:
            bins["< 1e-10"] += 1
        elif ev < 1e-5:
            bins["< 1e-05"] += 1
        elif ev < 0.01:
            bins["< 0.01"] += 1
        else:
            bins[">= 0.01"] += 1

    return bins


def identity_distribution(hits: list[BlastHit]) -> dict[str, int]:
    """Categorize hits into percent identity bins.

    Args:
        hits: List of BlastHit objects.

    Returns:
        Dictionary mapping bin label to count.
    """
    bins: dict[str, int] = {
        "95-100%": 0,
        "80-95%": 0,
        "60-80%": 0,
        "40-60%": 0,
        "< 40%": 0,
    }

    for hit in hits:
        pid = hit.pct_identity
        if pid >= 95.0:
            bins["95-100%"] += 1
        elif pid >= 80.0:
            bins["80-95%"] += 1
        elif pid >= 60.0:
            bins["60-80%"] += 1
        elif pid >= 40.0:
            bins["40-60%"] += 1
        else:
            bins["< 40%"] += 1

    return bins


def generate_report(
    all_hits: list[BlastHit],
    filtered_hits: list[BlastHit],
    groups: dict[str, QueryGroup],
    input_file: str,
    max_evalue: float,
    min_identity: float,
) -> str:
    """Generate a formatted text report of the BLAST analysis.

    Args:
        all_hits: All parsed hits (before filtering).
        filtered_hits: Hits after applying filters.
        groups: Hits grouped by query sequence (after filtering).
        input_file: Name of the input file.
        max_evalue: E-value threshold used.
        min_identity: Identity threshold used.

    Returns:
        Formatted report string.
    """
    lines: list[str] = []
    sep = "=" * 70
    sub_sep = "-" * 70

    # Header
    lines.append(sep)
    lines.append("              BLAST RESULT ANALYSIS REPORT")
    lines.append(sep)
    lines.append("")
    lines.append(f"  Input file:          {input_file}")
    lines.append(f"  E-value threshold:   {max_evalue:.2e}")
    lines.append(f"  Identity threshold:  {min_identity:.1f}%")
    lines.append(f"  Date:                2026-02-27")
    lines.append("")

    # --- Summary Statistics ---
    lines.append(sub_sep)
    lines.append("  SUMMARY STATISTICS")
    lines.append(sub_sep)
    lines.append("")

    unique_subjects = set(h.subject_id for h in filtered_hits)
    lines.append(f"  Total hits parsed:            {len(all_hits)}")
    lines.append(f"  Hits passing filters:         {len(filtered_hits)}")
    lines.append(f"  Unique query sequences:       {len(groups)}")
    lines.append(f"  Unique subject sequences:     {len(unique_subjects)}")
    lines.append("")

    if filtered_hits:
        identities = [h.pct_identity for h in filtered_hits]
        scores = [h.bit_score for h in filtered_hits]
        lengths = [h.alignment_length for h in filtered_hits]

        lines.append("  Percent Identity:")
        lines.append(f"    Mean:    {mean(identities):8.2f}%")
        lines.append(f"    Median:  {median(identities):8.2f}%")
        lines.append(f"    Min:     {min(identities):8.2f}%")
        lines.append(f"    Max:     {max(identities):8.2f}%")
        lines.append("")

        lines.append("  Bit Score:")
        lines.append(f"    Mean:    {mean(scores):10.1f}")
        lines.append(f"    Median:  {median(scores):10.1f}")
        lines.append(f"    Min:     {min(scores):10.1f}")
        lines.append(f"    Max:     {max(scores):10.1f}")
        lines.append("")

        lines.append("  Alignment Length:")
        lines.append(f"    Mean:    {mean(lengths):10.1f}")
        lines.append(f"    Median:  {median(lengths):10.1f}")
        lines.append(f"    Min:     {min(lengths):10d}")
        lines.append(f"    Max:     {max(lengths):10d}")
        lines.append("")

    # --- E-value Distribution ---
    lines.append(sub_sep)
    lines.append("  E-VALUE DISTRIBUTION")
    lines.append(sub_sep)
    lines.append("")

    ev_dist = evalue_distribution(filtered_hits)
    for label, count in ev_dist.items():
        bar = "#" * count
        lines.append(f"    {label:<18s}  {count:4d}  {bar}")
    lines.append("")

    # --- Identity Distribution ---
    lines.append(sub_sep)
    lines.append("  PERCENT IDENTITY DISTRIBUTION")
    lines.append(sub_sep)
    lines.append("")

    id_dist = identity_distribution(filtered_hits)
    for label, count in id_dist.items():
        bar = "#" * count
        lines.append(f"    {label:<10s}  {count:4d}  {bar}")
    lines.append("")

    # --- Best Hit Per Query ---
    lines.append(sub_sep)
    lines.append("  BEST HIT PER QUERY SEQUENCE")
    lines.append(sub_sep)
    lines.append("")

    for qid in sorted(groups.keys()):
        group = groups[qid]
        best = group.best_hit
        if best:
            lines.append(
                f"    {qid:<8s}  ->  {best.subject_id:<35s}  "
                f"Identity: {best.pct_identity:5.1f}%  "
                f"E-value: {best.evalue:.1e}  "
                f"Score: {best.bit_score:.1f}"
            )
    lines.append("")

    # --- Detailed Results Per Query ---
    lines.append(sub_sep)
    lines.append("  DETAILED RESULTS BY QUERY")
    lines.append(sub_sep)

    for qid in sorted(groups.keys()):
        group = groups[qid]
        lines.append("")
        lines.append(f"  Query: {qid} ({group.num_hits} hit{'s' if group.num_hits != 1 else ''})")
        lines.append(f"  {'─' * 66}")

        for rank, hit in enumerate(group.sorted_by_evalue(), start=1):
            lines.append(
                f"    {rank:3d}. {hit.subject_id:<35s}  "
                f"Id: {hit.pct_identity:5.1f}%  "
                f"E: {hit.evalue:10.1e}  "
                f"Score: {hit.bit_score:8.1f}  "
                f"Len: {hit.alignment_length}"
            )

    lines.append("")
    lines.append(sep)
    lines.append("  END OF REPORT")
    lines.append(sep)

    return "\n".join(lines)


def main() -> None:
    """Main entry point: parse arguments, run analysis, print/save report."""

    # Determine the project root (one level up from src/)
    script_dir = os.path.dirname(os.path.abspath(__file__))
    project_dir = os.path.dirname(script_dir)
    default_input = os.path.join(project_dir, "data", "blast_results.tsv")

    parser = argparse.ArgumentParser(
        description="Parse and analyze BLAST tabular output (outfmt 6)."
    )
    parser.add_argument(
        "--input", "-i",
        default=default_input,
        help="Path to BLAST tabular results file (default: data/blast_results.tsv)",
    )
    parser.add_argument(
        "--evalue", "-e",
        type=float,
        default=1e-5,
        help="Maximum E-value threshold (default: 1e-5)",
    )
    parser.add_argument(
        "--identity", "-p",
        type=float,
        default=0.0,
        help="Minimum percent identity threshold (default: 0.0)",
    )
    parser.add_argument(
        "--output", "-o",
        default=None,
        help="Save report to this file (default: print to stdout)",
    )

    args = parser.parse_args()

    # --- Validate input file ---
    if not os.path.isfile(args.input):
        print(f"ERROR: Input file not found: {args.input}", file=sys.stderr)
        sys.exit(1)

    # --- Parse ---
    print(f"Parsing BLAST results from: {args.input}")
    all_hits = parse_blast_file(args.input)
    print(f"  Parsed {len(all_hits)} hits.")

    if not all_hits:
        print("ERROR: No valid BLAST hits found in the input file.", file=sys.stderr)
        sys.exit(1)

    # --- Filter ---
    print(f"Filtering: E-value <= {args.evalue:.1e}, Identity >= {args.identity:.1f}%")
    filtered_hits = filter_hits(all_hits, max_evalue=args.evalue, min_identity=args.identity)
    print(f"  {len(filtered_hits)} hits passed filters.")

    if not filtered_hits:
        print("WARNING: No hits passed the filter criteria. Try relaxing thresholds.",
              file=sys.stderr)

    # --- Group ---
    groups = group_by_query(filtered_hits)
    print(f"  {len(groups)} unique query sequences.")

    # --- Generate report ---
    report = generate_report(
        all_hits=all_hits,
        filtered_hits=filtered_hits,
        groups=groups,
        input_file=os.path.basename(args.input),
        max_evalue=args.evalue,
        min_identity=args.identity,
    )

    # --- Output ---
    print()
    if args.output:
        output_path = args.output
        # Create output directory if needed
        output_dir = os.path.dirname(output_path)
        if output_dir:
            os.makedirs(output_dir, exist_ok=True)

        with open(output_path, "w") as fh:
            fh.write(report)
        print(f"Report saved to: {output_path}")
        print()

    print(report)


if __name__ == "__main__":
    main()
