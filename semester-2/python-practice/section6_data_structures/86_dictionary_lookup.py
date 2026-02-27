"""
Problem 86: Dictionary Lookup for Bioinformatics

Use dictionaries for fast O(1) lookup of:
- Codon to amino acid translation
- Gene ID to gene information mapping

Dictionaries are essential in bioinformatics for translating between
biological codes (codons, gene IDs, variant IDs) and their meanings.
"""

from typing import Optional


# Standard genetic code: codon -> amino acid
CODON_TABLE: dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def translate_codon(codon: str) -> Optional[str]:
    """Translate a single DNA codon to its amino acid (one-letter code).

    Args:
        codon: A 3-letter DNA string (e.g., 'ATG').

    Returns:
        Single-letter amino acid code, '*' for stop codons, or None if invalid.
    """
    return CODON_TABLE.get(codon.upper())


def translate_sequence(dna: str) -> str:
    """Translate a DNA coding sequence into a protein string.

    Reads in-frame from position 0, stops at first stop codon or end.

    Args:
        dna: DNA string whose length should be a multiple of 3.

    Returns:
        Protein string (single-letter amino acid codes).
    """
    protein = []
    for i in range(0, len(dna) - 2, 3):
        codon = dna[i:i + 3].upper()
        aa = CODON_TABLE.get(codon)
        if aa is None:
            protein.append("?")
        elif aa == "*":
            break
        else:
            protein.append(aa)
    return "".join(protein)


def build_gene_database() -> dict[str, dict]:
    """Build a sample gene information database using a dictionary.

    Returns:
        Dictionary mapping gene symbol to its metadata.
    """
    gene_db: dict[str, dict] = {
        "BRCA1": {
            "name": "Breast Cancer 1",
            "chromosome": "17",
            "start": 43044295,
            "end": 43170245,
            "strand": "-",
            "function": "DNA repair, tumor suppressor",
        },
        "TP53": {
            "name": "Tumor Protein P53",
            "chromosome": "17",
            "start": 7668402,
            "end": 7687550,
            "strand": "-",
            "function": "Cell cycle regulation, apoptosis",
        },
        "EGFR": {
            "name": "Epidermal Growth Factor Receptor",
            "chromosome": "7",
            "start": 55019017,
            "end": 55211628,
            "strand": "+",
            "function": "Cell signaling, growth factor receptor",
        },
        "CFTR": {
            "name": "Cystic Fibrosis Transmembrane Conductance Regulator",
            "chromosome": "7",
            "start": 117119149,
            "end": 117308718,
            "strand": "+",
            "function": "Chloride ion channel",
        },
    }
    return gene_db


def lookup_gene(gene_db: dict[str, dict], symbol: str) -> Optional[dict]:
    """Fast O(1) lookup of gene information by symbol.

    Args:
        gene_db: Gene information dictionary.
        symbol: Gene symbol (e.g., 'BRCA1').

    Returns:
        Gene info dict or None if not found.
    """
    return gene_db.get(symbol.upper())


def reverse_lookup(gene_db: dict[str, dict], chromosome: str) -> list[str]:
    """Find all genes on a given chromosome.

    Args:
        gene_db: Gene information dictionary.
        chromosome: Chromosome identifier (e.g., '17').

    Returns:
        List of gene symbols on that chromosome.
    """
    return [
        symbol for symbol, info in gene_db.items()
        if info["chromosome"] == chromosome
    ]


if __name__ == "__main__":
    # --- Codon translation demo ---
    print("=== Codon Translation ===")
    test_codons = ["ATG", "TAA", "GCT", "TGG", "XYZ"]
    for codon in test_codons:
        result = translate_codon(codon)
        print(f"  {codon} -> {result}")

    print("\n=== Sequence Translation ===")
    cds = "ATGGCTAACTGA"
    protein = translate_sequence(cds)
    print(f"  DNA: {cds}")
    print(f"  Protein: {protein}")

    cds2 = "ATGAAAGCTTTTGGATAA"
    protein2 = translate_sequence(cds2)
    print(f"  DNA: {cds2}")
    print(f"  Protein: {protein2}")

    # --- Gene database demo ---
    print("\n=== Gene Database Lookup ===")
    db = build_gene_database()

    for gene in ["BRCA1", "TP53", "MYC"]:
        info = lookup_gene(db, gene)
        if info:
            print(f"  {gene}: {info['name']} (chr{info['chromosome']}:{info['start']}-{info['end']})")
            print(f"    Function: {info['function']}")
        else:
            print(f"  {gene}: Not found in database")

    print("\n=== Genes on Chromosome 17 ===")
    chr17_genes = reverse_lookup(db, "17")
    print(f"  {chr17_genes}")
