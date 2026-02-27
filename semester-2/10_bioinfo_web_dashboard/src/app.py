#!/usr/bin/env python3
"""
Bioinformatics Web Dashboard
=============================
A Flask web application providing three bioinformatics tools:
  1. DNA Analysis   - nucleotide counts, GC content, reverse complement, transcription
  2. Protein Analysis - amino acid composition, molecular weight, residue categories
  3. Sequence Alignment - Needleman-Wunsch global pairwise alignment

Run: python src/app.py
Open: http://127.0.0.1:5000
"""

import os
import sys
from typing import Optional
from flask import Flask, render_template, request

# ---------------------------------------------------------------------------
# Flask app setup
# ---------------------------------------------------------------------------

# Templates are in the templates/ directory at project root
script_dir = os.path.dirname(os.path.abspath(__file__))
project_dir = os.path.dirname(script_dir)
template_dir = os.path.join(project_dir, "templates")

app = Flask(__name__, template_folder=template_dir)


# ---------------------------------------------------------------------------
# DNA Analysis functions
# ---------------------------------------------------------------------------

def clean_sequence(raw: str, valid_chars: str = "ATGCURYNWSMKHBVD-") -> str:
    """Remove whitespace, numbers, and FASTA headers from a sequence string.

    Args:
        raw: Raw input string (may contain headers, spaces, digits).
        valid_chars: Allowed characters (case-insensitive).

    Returns:
        Cleaned uppercase sequence string.
    """
    lines: list[str] = []
    for line in raw.strip().splitlines():
        line = line.strip()
        if line.startswith(">"):
            continue  # Skip FASTA headers
        lines.append(line)

    joined = "".join(lines).upper()
    # Remove digits and spaces
    cleaned = "".join(ch for ch in joined if ch in valid_chars)
    return cleaned


def nucleotide_counts(seq: str) -> dict[str, int]:
    """Count occurrences of each nucleotide.

    Args:
        seq: DNA sequence string (uppercase).

    Returns:
        Dictionary mapping nucleotide to count.
    """
    counts: dict[str, int] = {"A": 0, "T": 0, "G": 0, "C": 0}
    for ch in seq:
        if ch in counts:
            counts[ch] += 1
    return counts


def gc_content(seq: str) -> float:
    """Calculate GC content as a percentage.

    Args:
        seq: DNA sequence string.

    Returns:
        GC percentage (0-100).
    """
    if not seq:
        return 0.0
    gc = sum(1 for ch in seq if ch in "GC")
    return (gc / len(seq)) * 100.0


def reverse_complement(seq: str) -> str:
    """Generate the reverse complement of a DNA sequence.

    Args:
        seq: DNA sequence string (uppercase).

    Returns:
        Reverse complement string.
    """
    complement_map: dict[str, str] = {
        "A": "T", "T": "A", "G": "C", "C": "G",
        "R": "Y", "Y": "R", "N": "N",
        "W": "W", "S": "S", "M": "K", "K": "M",
    }
    comp = [complement_map.get(ch, ch) for ch in seq]
    return "".join(reversed(comp))


def transcribe(seq: str) -> str:
    """Transcribe DNA to mRNA (replace T with U).

    Args:
        seq: DNA sequence string.

    Returns:
        mRNA sequence string.
    """
    return seq.replace("T", "U")


def analyze_dna(raw_sequence: str) -> dict:
    """Run full DNA analysis and return results as a dictionary.

    Args:
        raw_sequence: Raw user input.

    Returns:
        Dictionary with all analysis results.
    """
    seq = clean_sequence(raw_sequence, "ATGCNRYSWMKHBVD")

    if not seq:
        return {"error": "No valid DNA sequence found. Please enter a sequence containing A, T, G, C."}

    counts = nucleotide_counts(seq)
    gc = gc_content(seq)
    rev_comp = reverse_complement(seq)
    mrna = transcribe(seq)

    # AT/GC ratio
    at_count = counts["A"] + counts["T"]
    gc_count = counts["G"] + counts["C"]
    at_gc_ratio = at_count / gc_count if gc_count > 0 else float("inf")

    return {
        "sequence": seq,
        "length": len(seq),
        "counts": counts,
        "gc_content": round(gc, 2),
        "at_gc_ratio": round(at_gc_ratio, 3),
        "reverse_complement": rev_comp,
        "mrna": mrna,
    }


# ---------------------------------------------------------------------------
# Protein Analysis functions
# ---------------------------------------------------------------------------

# Average molecular weights of amino acid residues (in Daltons)
# These are residue weights (water already subtracted for peptide bond)
AMINO_ACID_WEIGHTS: dict[str, float] = {
    "A": 71.08,  "R": 156.19, "N": 114.10, "D": 115.09, "C": 103.14,
    "E": 129.12, "Q": 128.13, "G": 57.05,  "H": 137.14, "I": 113.16,
    "L": 113.16, "K": 128.17, "M": 131.20, "F": 147.18, "P": 97.12,
    "S": 87.08,  "T": 101.10, "W": 186.21, "Y": 163.18, "V": 99.13,
}

# Water molecule weight (added once per protein)
WATER_WEIGHT: float = 18.015

# Amino acid categories
AA_CATEGORIES: dict[str, list[str]] = {
    "Nonpolar (hydrophobic)": ["G", "A", "V", "L", "I", "P", "F", "M", "W"],
    "Polar (uncharged)": ["S", "T", "C", "Y", "N", "Q"],
    "Positively charged": ["K", "R", "H"],
    "Negatively charged": ["D", "E"],
}

# Full amino acid names
AA_NAMES: dict[str, str] = {
    "A": "Alanine",    "R": "Arginine",   "N": "Asparagine", "D": "Aspartate",
    "C": "Cysteine",   "E": "Glutamate",  "Q": "Glutamine",  "G": "Glycine",
    "H": "Histidine",  "I": "Isoleucine", "L": "Leucine",    "K": "Lysine",
    "M": "Methionine", "F": "Phenylalanine", "P": "Proline", "S": "Serine",
    "T": "Threonine",  "W": "Tryptophan", "Y": "Tyrosine",   "V": "Valine",
}


def amino_acid_composition(seq: str) -> list[dict]:
    """Calculate amino acid composition.

    Args:
        seq: Protein sequence string (uppercase, single-letter codes).

    Returns:
        List of dicts with aa, name, count, percentage for each amino acid found.
    """
    total = len(seq)
    if total == 0:
        return []

    counts: dict[str, int] = {}
    for ch in seq:
        if ch in AMINO_ACID_WEIGHTS:
            counts[ch] = counts.get(ch, 0) + 1

    composition: list[dict] = []
    for aa in sorted(AMINO_ACID_WEIGHTS.keys()):
        count = counts.get(aa, 0)
        if count > 0:
            composition.append({
                "aa": aa,
                "name": AA_NAMES.get(aa, aa),
                "count": count,
                "percentage": round((count / total) * 100.0, 1),
            })

    return composition


def molecular_weight(seq: str) -> float:
    """Calculate the approximate molecular weight of a protein.

    MW = sum of residue weights + water (one water molecule per protein).

    Args:
        seq: Protein sequence string.

    Returns:
        Molecular weight in Daltons.
    """
    weight = WATER_WEIGHT
    for ch in seq:
        weight += AMINO_ACID_WEIGHTS.get(ch, 0.0)
    return weight


def category_breakdown(seq: str) -> list[dict]:
    """Categorize amino acids into biochemical groups.

    Args:
        seq: Protein sequence string.

    Returns:
        List of dicts with category, count, percentage.
    """
    total = len(seq)
    if total == 0:
        return []

    results: list[dict] = []
    for category, residues in AA_CATEGORIES.items():
        count = sum(1 for ch in seq if ch in residues)
        results.append({
            "category": category,
            "residues": ", ".join(residues),
            "count": count,
            "percentage": round((count / total) * 100.0, 1),
        })

    return results


def analyze_protein(raw_sequence: str) -> dict:
    """Run full protein analysis.

    Args:
        raw_sequence: Raw user input.

    Returns:
        Dictionary with all analysis results.
    """
    valid_aa = "".join(AMINO_ACID_WEIGHTS.keys())
    seq = clean_sequence(raw_sequence, valid_aa)

    if not seq:
        return {"error": "No valid protein sequence found. Use single-letter amino acid codes (e.g., MVLSPADKTNVK)."}

    comp = amino_acid_composition(seq)
    mw = molecular_weight(seq)
    categories = category_breakdown(seq)

    return {
        "sequence": seq,
        "length": len(seq),
        "molecular_weight": round(mw, 2),
        "composition": comp,
        "categories": categories,
    }


# ---------------------------------------------------------------------------
# Needleman-Wunsch Alignment
# ---------------------------------------------------------------------------

def needleman_wunsch(
    seq1: str,
    seq2: str,
    match_score: int = 2,
    mismatch_penalty: int = -1,
    gap_penalty: int = -2,
) -> dict:
    """Perform Needleman-Wunsch global pairwise alignment.

    Args:
        seq1: First sequence.
        seq2: Second sequence.
        match_score: Score for a match.
        mismatch_penalty: Penalty for a mismatch.
        gap_penalty: Penalty for a gap.

    Returns:
        Dictionary with aligned sequences, score, and statistics.
    """
    n = len(seq1)
    m = len(seq2)

    # Initialize scoring matrix
    score_matrix: list[list[int]] = [[0] * (m + 1) for _ in range(n + 1)]

    # Initialize first column and first row
    for i in range(1, n + 1):
        score_matrix[i][0] = i * gap_penalty
    for j in range(1, m + 1):
        score_matrix[0][j] = j * gap_penalty

    # Fill the matrix
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            if seq1[i - 1] == seq2[j - 1]:
                diag = score_matrix[i - 1][j - 1] + match_score
            else:
                diag = score_matrix[i - 1][j - 1] + mismatch_penalty

            up = score_matrix[i - 1][j] + gap_penalty      # gap in seq2
            left = score_matrix[i][j - 1] + gap_penalty     # gap in seq1

            score_matrix[i][j] = max(diag, up, left)

    # Traceback
    aligned1: list[str] = []
    aligned2: list[str] = []
    i, j = n, m

    while i > 0 or j > 0:
        if i > 0 and j > 0:
            if seq1[i - 1] == seq2[j - 1]:
                current_diag = score_matrix[i - 1][j - 1] + match_score
            else:
                current_diag = score_matrix[i - 1][j - 1] + mismatch_penalty

            if score_matrix[i][j] == current_diag:
                aligned1.append(seq1[i - 1])
                aligned2.append(seq2[j - 1])
                i -= 1
                j -= 1
                continue

        if i > 0 and score_matrix[i][j] == score_matrix[i - 1][j] + gap_penalty:
            aligned1.append(seq1[i - 1])
            aligned2.append("-")
            i -= 1
        else:
            aligned1.append("-")
            aligned2.append(seq2[j - 1])
            j -= 1

    aligned1.reverse()
    aligned2.reverse()

    aln1 = "".join(aligned1)
    aln2 = "".join(aligned2)

    # Build match line
    match_line: list[str] = []
    matches = 0
    mismatches = 0
    gaps = 0

    for a, b in zip(aln1, aln2):
        if a == "-" or b == "-":
            match_line.append(" ")
            gaps += 1
        elif a == b:
            match_line.append("|")
            matches += 1
        else:
            match_line.append(".")
            mismatches += 1

    alignment_length = len(aln1)
    identity_pct = (matches / alignment_length * 100.0) if alignment_length > 0 else 0.0

    return {
        "aligned1": aln1,
        "aligned2": aln2,
        "match_line": "".join(match_line),
        "score": score_matrix[n][m],
        "matches": matches,
        "mismatches": mismatches,
        "gaps": gaps,
        "alignment_length": alignment_length,
        "identity": round(identity_pct, 1),
        "match_score": match_score,
        "mismatch_penalty": mismatch_penalty,
        "gap_penalty": gap_penalty,
    }


def align_sequences(raw_seq1: str, raw_seq2: str) -> dict:
    """Clean sequences and run alignment.

    Args:
        raw_seq1: Raw input for sequence 1.
        raw_seq2: Raw input for sequence 2.

    Returns:
        Alignment results dictionary.
    """
    valid = "ATGCURYNWSMKHBVD" + "".join(AMINO_ACID_WEIGHTS.keys())
    seq1 = clean_sequence(raw_seq1, valid)
    seq2 = clean_sequence(raw_seq2, valid)

    if not seq1 or not seq2:
        return {"error": "Please provide two valid sequences for alignment."}

    # Limit sequence length to avoid excessive computation
    max_len = 500
    if len(seq1) > max_len or len(seq2) > max_len:
        return {"error": f"Sequences are too long (max {max_len} characters each for web alignment)."}

    return needleman_wunsch(seq1, seq2)


# ---------------------------------------------------------------------------
# Flask Routes
# ---------------------------------------------------------------------------

@app.route("/")
def index():
    """Home page with navigation to all tools."""
    return render_template("index.html")


@app.route("/dna", methods=["GET", "POST"])
def dna_analysis():
    """DNA analysis tool page."""
    results = None
    sequence_input = ""

    if request.method == "POST":
        sequence_input = request.form.get("sequence", "")
        results = analyze_dna(sequence_input)

    return render_template("dna_analysis.html",
                           results=results,
                           sequence_input=sequence_input)


@app.route("/protein", methods=["GET", "POST"])
def protein_analysis():
    """Protein analysis tool page."""
    results = None
    sequence_input = ""

    if request.method == "POST":
        sequence_input = request.form.get("sequence", "")
        results = analyze_protein(sequence_input)

    return render_template("protein_analysis.html",
                           results=results,
                           sequence_input=sequence_input)


@app.route("/alignment", methods=["GET", "POST"])
def alignment():
    """Sequence alignment tool page."""
    results = None
    seq1_input = ""
    seq2_input = ""

    if request.method == "POST":
        seq1_input = request.form.get("sequence1", "")
        seq2_input = request.form.get("sequence2", "")
        results = align_sequences(seq1_input, seq2_input)

    return render_template("alignment.html",
                           results=results,
                           seq1_input=seq1_input,
                           seq2_input=seq2_input)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    print("=" * 50)
    print("  Bioinformatics Web Dashboard")
    print("  Open: http://127.0.0.1:5000")
    print("=" * 50)
    app.run(debug=True, host="127.0.0.1", port=5000)
