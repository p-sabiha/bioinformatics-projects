#!/usr/bin/env python3
"""
Mass Spectrometry Data Analysis
================================
Performs peptide mass fingerprinting (PMF) analysis:
  - Reads mass spectrum data (m/z and intensities)
  - Identifies peaks above a noise threshold
  - Performs in-silico tryptic digest of a target protein
  - Calculates theoretical peptide monoisotopic masses
  - Matches experimental peaks to theoretical masses
  - Computes sequence coverage and reports identification results

Author: Bioinformatics Portfolio Project
Date: 2026-02-27
"""

import csv
import os
from typing import Optional


# ---------------------------------------------------------------------------
# Constants: Monoisotopic amino acid residue masses (in Daltons)
# ---------------------------------------------------------------------------
# These are the residue masses — the mass each amino acid contributes when
# incorporated into a peptide chain (i.e., after losing water during bond
# formation). To get the intact peptide mass, add H2O (18.01056 Da).

RESIDUE_MASS: dict[str, float] = {
    "A":  71.03711,  "R": 156.10111, "N": 114.04293, "D": 115.02694,
    "C": 103.00919,  "E": 129.04259, "Q": 128.05858, "G":  57.02146,
    "H": 137.05891,  "I": 113.08406, "L": 113.08406, "K": 128.09496,
    "M": 131.04049,  "F": 147.06841, "P":  97.05276, "S":  87.03203,
    "T": 101.04768,  "W": 186.07931, "Y": 163.06333, "V":  99.06841,
}

WATER_MASS: float = 18.01056  # H2O added for intact peptide


# ---------------------------------------------------------------------------
# Data classes
# ---------------------------------------------------------------------------

class SpectrumPeak:
    """Represents a single peak in a mass spectrum."""

    def __init__(self, mz: float, intensity: float) -> None:
        self.mz = mz
        self.intensity = intensity

    def __repr__(self) -> str:
        return f"Peak(m/z={self.mz:.2f}, I={self.intensity:.0f})"


class Peptide:
    """Represents a theoretical peptide from protein digestion."""

    def __init__(self, sequence: str, start: int, end: int) -> None:
        self.sequence = sequence
        self.start = start        # 1-based start position in protein
        self.end = end            # 1-based end position in protein
        self.mass = self._calculate_mass()

    def _calculate_mass(self) -> float:
        """
        Calculate the monoisotopic mass of the intact peptide.

        Peptide mass = sum of residue masses + H2O
        (One water molecule accounts for the N-terminal H and C-terminal OH.)
        """
        total = WATER_MASS
        for aa in self.sequence:
            total += RESIDUE_MASS.get(aa, 0.0)
        return total

    def __repr__(self) -> str:
        return f"Peptide({self.sequence}, {self.mass:.4f} Da)"


class PeptideMatch:
    """A match between an experimental peak and a theoretical peptide."""

    def __init__(self, peak: SpectrumPeak, peptide: Peptide,
                 mass_error: float) -> None:
        self.peak = peak
        self.peptide = peptide
        self.mass_error = mass_error   # in Daltons


# ---------------------------------------------------------------------------
# Spectrum I/O
# ---------------------------------------------------------------------------

def read_spectrum(filepath: str) -> list[SpectrumPeak]:
    """
    Read a mass spectrum from a CSV file.

    Expected format: m/z,intensity (with header row).
    """
    peaks: list[SpectrumPeak] = []

    with open(filepath, "r") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            mz = float(row["m/z"])
            intensity = float(row["intensity"])
            peaks.append(SpectrumPeak(mz, intensity))

    # Sort by m/z
    peaks.sort(key=lambda p: p.mz)
    return peaks


# ---------------------------------------------------------------------------
# Peak detection
# ---------------------------------------------------------------------------

def detect_peaks(spectrum: list[SpectrumPeak],
                 intensity_threshold: float = 0.0,
                 relative_threshold: float = 0.10) -> list[SpectrumPeak]:
    """
    Identify significant peaks above a noise threshold.

    A peak is considered significant if its intensity exceeds:
      max(intensity_threshold, relative_threshold * max_intensity)

    This filters out noise while retaining biologically relevant signals.
    """
    if not spectrum:
        return []

    max_intensity = max(p.intensity for p in spectrum)
    threshold = max(intensity_threshold, relative_threshold * max_intensity)

    significant: list[SpectrumPeak] = []
    for peak in spectrum:
        if peak.intensity >= threshold:
            significant.append(peak)

    return significant


# ---------------------------------------------------------------------------
# Protein sequence I/O
# ---------------------------------------------------------------------------

def read_protein_sequence(filepath: str) -> tuple[str, str]:
    """
    Read a protein sequence from a FASTA-like text file.

    Returns (header, sequence).
    """
    header = ""
    sequence_lines: list[str] = []

    with open(filepath, "r") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                header = line[1:].strip()
            elif line:
                # Remove any whitespace or numbers in sequence lines
                clean = "".join(ch for ch in line if ch.isalpha())
                sequence_lines.append(clean.upper())

    return header, "".join(sequence_lines)


# ---------------------------------------------------------------------------
# In-silico tryptic digest
# ---------------------------------------------------------------------------

def trypsin_digest(sequence: str,
                   min_length: int = 4,
                   max_length: int = 40,
                   missed_cleavages: int = 0) -> list[Peptide]:
    """
    Perform in-silico tryptic digestion.

    Trypsin rules:
      - Cleaves the peptide bond C-terminal to Lysine (K) and Arginine (R)
      - Does NOT cleave if K or R is followed by Proline (P)
      - This is the "KR not P" rule

    Parameters:
        sequence: Protein amino acid sequence (one-letter codes)
        min_length: Minimum peptide length to retain
        max_length: Maximum peptide length to retain
        missed_cleavages: Number of allowed missed cleavage sites (0 = fully cleaved)

    Returns:
        List of Peptide objects with mass and position information
    """
    # Step 1: Find all cleavage sites
    cleavage_sites: list[int] = []
    for i in range(len(sequence) - 1):
        if sequence[i] in ("K", "R"):
            # Check if next residue is Proline
            if sequence[i + 1] != "P":
                cleavage_sites.append(i + 1)  # Cut AFTER K/R

    # Handle the last residue if it's K or R
    if sequence and sequence[-1] in ("K", "R"):
        cleavage_sites.append(len(sequence))

    # Remove duplicates and sort
    cleavage_sites = sorted(set(cleavage_sites))

    # Step 2: Generate peptide fragments
    # Start positions include 0 (beginning) and all cleavage sites
    starts = [0] + cleavage_sites
    # End positions include all cleavage sites and the sequence length
    ends = cleavage_sites + [len(sequence)]

    # Generate fully cleaved peptides
    base_peptides: list[tuple[int, int]] = []
    for i in range(len(starts)):
        if i < len(ends):
            s, e = starts[i], ends[i]
            if s < e:
                base_peptides.append((s, e))

    # Step 3: Generate peptides with missed cleavages
    all_fragments: list[tuple[int, int]] = []
    for mc in range(missed_cleavages + 1):
        for i in range(len(base_peptides) - mc):
            s = base_peptides[i][0]
            e = base_peptides[i + mc][1]
            all_fragments.append((s, e))

    # Step 4: Build Peptide objects, filtering by length
    peptides: list[Peptide] = []
    seen: set[str] = set()

    for s, e in all_fragments:
        seq = sequence[s:e]
        if min_length <= len(seq) <= max_length and seq not in seen:
            seen.add(seq)
            peptides.append(Peptide(seq, s + 1, e))  # 1-based positions

    # Sort by mass
    peptides.sort(key=lambda p: p.mass)
    return peptides


# ---------------------------------------------------------------------------
# Peak matching
# ---------------------------------------------------------------------------

def match_peaks(peaks: list[SpectrumPeak],
                peptides: list[Peptide],
                tolerance_da: float = 1.0) -> list[PeptideMatch]:
    """
    Match experimental peaks to theoretical peptide masses.

    For each peak, find the closest theoretical peptide mass within
    the specified tolerance (in Daltons).

    In real PMF, singly charged ions [M+H]+ have m/z = mass + 1.00728,
    but for simplicity we compare m/z directly to peptide mass.
    """
    matches: list[PeptideMatch] = []

    for peak in peaks:
        best_match: Optional[Peptide] = None
        best_error = float("inf")

        for peptide in peptides:
            error = abs(peak.mz - peptide.mass)
            if error < tolerance_da and error < best_error:
                best_error = error
                best_match = peptide

        if best_match is not None:
            matches.append(PeptideMatch(peak, best_match, best_error))

    return matches


# ---------------------------------------------------------------------------
# Sequence coverage
# ---------------------------------------------------------------------------

def calculate_coverage(sequence: str,
                       matches: list[PeptideMatch]) -> tuple[float, str]:
    """
    Calculate sequence coverage from matched peptides.

    Returns:
        (coverage_percentage, coverage_map_string)

    The coverage map uses:
      '#' for covered positions
      '-' for uncovered positions
    """
    covered = [False] * len(sequence)

    for match in matches:
        start = match.peptide.start - 1   # Convert to 0-based
        end = match.peptide.end
        for i in range(start, min(end, len(sequence))):
            covered[i] = True

    covered_count = sum(covered)
    coverage_pct = 100.0 * covered_count / len(sequence) if sequence else 0.0

    # Build coverage map string
    coverage_map = "".join("#" if c else "-" for c in covered)

    return coverage_pct, coverage_map


# ---------------------------------------------------------------------------
# Protein molecular weight
# ---------------------------------------------------------------------------

def protein_molecular_weight(sequence: str) -> float:
    """Calculate the monoisotopic molecular weight of a protein."""
    total = WATER_MASS
    for aa in sequence:
        total += RESIDUE_MASS.get(aa, 0.0)
    return total


# ---------------------------------------------------------------------------
# Report generation
# ---------------------------------------------------------------------------

def generate_report(
    spectrum_path: str,
    protein_path: str,
    header: str,
    sequence: str,
    all_peaks: list[SpectrumPeak],
    significant_peaks: list[SpectrumPeak],
    peptides: list[Peptide],
    matches: list[PeptideMatch],
    coverage_pct: float,
    coverage_map: str,
) -> str:
    """Generate a comprehensive text report of the PMF analysis."""
    lines: list[str] = []

    lines.append("=" * 70)
    lines.append("     MASS SPECTROMETRY - PEPTIDE MASS FINGERPRINTING REPORT")
    lines.append("=" * 70)

    # --- Input summary ---
    lines.append(f"\nSpectrum file : {os.path.basename(spectrum_path)}")
    lines.append(f"Protein file  : {os.path.basename(protein_path)}")

    # --- Spectrum summary ---
    lines.append("\n--- Spectrum Summary ---")
    lines.append(f"  Total data points     : {len(all_peaks)}")
    lines.append(f"  Significant peaks     : {len(significant_peaks)}")
    if all_peaks:
        lines.append(
            f"  m/z range             : {all_peaks[0].mz:.2f} - "
            f"{all_peaks[-1].mz:.2f} Da"
        )
        max_i = max(p.intensity for p in all_peaks)
        lines.append(f"  Max intensity         : {max_i:.0f}")

    # --- Significant peaks ---
    lines.append("\n--- Significant Peaks ---")
    lines.append(f"  {'m/z':>10}  {'Intensity':>10}")
    lines.append(f"  {'-' * 10}  {'-' * 10}")
    for peak in significant_peaks:
        lines.append(f"  {peak.mz:>10.2f}  {peak.intensity:>10.0f}")

    # --- Protein summary ---
    lines.append("\n--- Protein Information ---")
    lines.append(f"  Header: {header}")
    lines.append(f"  Length: {len(sequence)} amino acids")
    mw = protein_molecular_weight(sequence)
    lines.append(f"  Molecular weight: {mw:.2f} Da ({mw / 1000:.2f} kDa)")

    # --- Tryptic peptides ---
    lines.append(f"\n--- Tryptic Digest Results ({len(peptides)} peptides) ---")
    lines.append(
        f"  {'#':>3}  {'Sequence':<35} {'Mass (Da)':>10}  "
        f"{'Start':>5} {'End':>5}"
    )
    lines.append(
        f"  {'-' * 3}  {'-' * 35} {'-' * 10}  {'-' * 5} {'-' * 5}"
    )
    for i, pep in enumerate(peptides, 1):
        seq_display = pep.sequence
        if len(seq_display) > 35:
            seq_display = seq_display[:32] + "..."
        lines.append(
            f"  {i:>3}  {seq_display:<35} {pep.mass:>10.4f}  "
            f"{pep.start:>5} {pep.end:>5}"
        )

    # --- Matched peptides ---
    lines.append(f"\n--- Matched Peptides ({len(matches)} matches) ---")
    if matches:
        lines.append(
            f"  {'Exp m/z':>10}  {'Theo Mass':>10}  {'Error':>8}  "
            f"{'Peptide Sequence':<35}"
        )
        lines.append(
            f"  {'-' * 10}  {'-' * 10}  {'-' * 8}  {'-' * 35}"
        )
        for m in sorted(matches, key=lambda x: x.peak.mz):
            seq_display = m.peptide.sequence
            if len(seq_display) > 35:
                seq_display = seq_display[:32] + "..."
            lines.append(
                f"  {m.peak.mz:>10.2f}  {m.peptide.mass:>10.4f}  "
                f"{m.mass_error:>8.4f}  {seq_display:<35}"
            )
    else:
        lines.append("  No matches found.")

    # --- Sequence coverage ---
    lines.append(f"\n--- Sequence Coverage ---")
    lines.append(f"  Coverage: {coverage_pct:.1f}%")
    lines.append(f"  Matched residues: "
                 f"{sum(1 for c in coverage_map if c == '#')}/{len(sequence)}")

    # Print coverage map in blocks
    lines.append("\n  Sequence and coverage map:")
    for start in range(0, len(sequence), 60):
        end = min(start + 60, len(sequence))
        seq_line = sequence[start:end]
        cov_line = coverage_map[start:end]
        # Add spacing every 10 characters for readability
        seq_formatted = " ".join(
            seq_line[j:j + 10] for j in range(0, len(seq_line), 10)
        )
        cov_formatted = " ".join(
            cov_line[j:j + 10] for j in range(0, len(cov_line), 10)
        )
        lines.append(f"  {start + 1:>4}  {seq_formatted}")
        lines.append(f"        {cov_formatted}")
        lines.append("")

    lines.append("=" * 70)
    lines.append("  End of Report")
    lines.append("=" * 70)

    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    """Run the mass spectrometry PMF analysis pipeline."""
    # Resolve paths relative to this script's location
    script_dir = os.path.dirname(os.path.abspath(__file__))
    project_dir = os.path.dirname(script_dir)
    spectrum_path = os.path.join(project_dir, "data", "spectrum.csv")
    protein_path = os.path.join(project_dir, "data", "protein_sequence.txt")
    output_path = os.path.join(project_dir, "output", "mass_spec_report.txt")

    # Ensure output directory exists
    os.makedirs(os.path.dirname(output_path), exist_ok=True)

    print("Mass Spectrometry - Peptide Mass Fingerprinting Analysis")
    print("-" * 55)

    # Step 1: Read the mass spectrum
    print(f"\n1. Reading spectrum: {spectrum_path}")
    all_peaks = read_spectrum(spectrum_path)
    print(f"   Loaded {len(all_peaks)} data points.")

    # Step 2: Detect significant peaks
    print("\n2. Detecting significant peaks (>10% max intensity)...")
    significant_peaks = detect_peaks(all_peaks, relative_threshold=0.10)
    print(f"   Found {len(significant_peaks)} significant peaks.")

    # Step 3: Read protein sequence
    print(f"\n3. Reading protein sequence: {protein_path}")
    header, sequence = read_protein_sequence(protein_path)
    print(f"   Protein: {header[:60]}...")
    print(f"   Length: {len(sequence)} amino acids")
    mw = protein_molecular_weight(sequence)
    print(f"   Molecular weight: {mw:.2f} Da")

    # Step 4: Tryptic digest
    print("\n4. Performing in-silico tryptic digest...")
    peptides = trypsin_digest(sequence, min_length=4, max_length=40,
                              missed_cleavages=1)
    print(f"   Generated {len(peptides)} peptides "
          f"(0-1 missed cleavages, length 4-40).")
    print("   Mass range: "
          f"{peptides[0].mass:.2f} - {peptides[-1].mass:.2f} Da")

    # Step 5: Match peaks to peptides
    print("\n5. Matching experimental peaks to theoretical peptides...")
    print("   Tolerance: 1.0 Da")
    matches = match_peaks(significant_peaks, peptides, tolerance_da=1.0)
    print(f"   Found {len(matches)} matches.")

    if matches:
        print("\n   Top matches:")
        for m in sorted(matches, key=lambda x: x.peak.intensity, reverse=True)[:5]:
            print(f"     m/z {m.peak.mz:>8.2f} -> {m.peptide.sequence:<25} "
                  f"(error: {m.mass_error:.4f} Da)")

    # Step 6: Calculate sequence coverage
    print("\n6. Calculating sequence coverage...")
    coverage_pct, coverage_map = calculate_coverage(sequence, matches)
    print(f"   Sequence coverage: {coverage_pct:.1f}%")

    # Step 7: Generate and save report
    print(f"\n7. Generating report...")
    report = generate_report(
        spectrum_path, protein_path, header, sequence,
        all_peaks, significant_peaks, peptides, matches,
        coverage_pct, coverage_map,
    )

    with open(output_path, "w") as fh:
        fh.write(report)
    print(f"   Report saved to: {output_path}")

    print("\n" + "=" * 55)
    print("Full report:\n")
    print(report)


if __name__ == "__main__":
    main()
