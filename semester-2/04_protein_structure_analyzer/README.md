# Project 4: Protein Structure Analyzer

## Problem Statement

Proteins are complex macromolecules whose function is intimately tied to their
three-dimensional structure. The Protein Data Bank (PDB) is the primary repository
for experimentally determined 3D structures of proteins, nucleic acids, and complex
assemblies. Understanding how to parse and analyze PDB files is a fundamental skill
in structural bioinformatics.

This project builds a tool that reads a PDB file, extracts structural information,
and performs basic analyses including residue counting, backbone dihedral angle
calculation, center of mass computation, and secondary structure assignment.

## Background: Protein Structure Levels

| Level       | Description                                            | Example                        |
|-------------|--------------------------------------------------------|--------------------------------|
| Primary     | Linear amino acid sequence                             | MKWVTFISLLLF...                |
| Secondary   | Local folding patterns stabilized by hydrogen bonds    | Alpha-helices, beta-sheets     |
| Tertiary    | Overall 3D fold of a single polypeptide chain          | Globular, fibrous shapes       |
| Quaternary  | Assembly of multiple polypeptide chains (subunits)     | Hemoglobin (4 subunits)        |

### The PDB Format

PDB files are column-formatted text files. The most important record type is `ATOM`:

```
ATOM      1  N   ALA A   1      27.340  24.430   2.614  1.00  9.67           N
```

| Columns  | Field           | Description                     |
|----------|-----------------|---------------------------------|
| 1-6      | Record type     | "ATOM" for standard residues    |
| 7-11     | Atom serial     | Unique atom number              |
| 13-16    | Atom name       | e.g., CA, N, C, O               |
| 18-20    | Residue name    | Three-letter amino acid code    |
| 22       | Chain ID        | Polypeptide chain identifier    |
| 23-26    | Residue seq num | Residue number in the chain     |
| 31-38    | X coordinate    | Angstroms                       |
| 39-46    | Y coordinate    | Angstroms                       |
| 47-54    | Z coordinate    | Angstroms                       |

### Backbone Dihedral Angles

The protein backbone is defined by repeating N-CA-C units. Two key dihedral
(torsion) angles describe the backbone conformation:

- **Phi (φ):** C(i-1) - N(i) - CA(i) - C(i)
- **Psi (ψ):** N(i) - CA(i) - C(i) - N(i+1)

A **Ramachandran plot** maps phi vs. psi angles. Certain regions correspond to
specific secondary structures:

- **Alpha-helix:** φ ≈ -60°, ψ ≈ -47°
- **Beta-sheet:** φ ≈ -120°, ψ ≈ +130°

## Solution Approach

1. Parse each ATOM record to extract atom name, residue, chain, coordinates
2. Group atoms by residue to reconstruct the amino acid sequence
3. Extract backbone atoms (N, CA, C) for dihedral angle calculation
4. Use vector math to compute phi/psi angles
5. Classify secondary structure from angle ranges
6. Compute center of mass from all atom coordinates
7. Report comprehensive structure statistics

## Key Concepts

- PDB file format and column-based parsing
- Protein backbone geometry (N-CA-C repeat)
- Dihedral (torsion) angle calculation using vector cross products
- Ramachandran plot regions and secondary structure
- Center of mass calculation
- Three-letter to one-letter amino acid code conversion

## Files

```
04_protein_structure_analyzer/
├── README.md
├── src/
│   └── structure_analyzer.py    # Main analysis script
├── data/
│   └── sample_protein.pdb       # Sample PDB file (~50 residues)
└── output/                      # Results written here
```

## How to Run

From inside the `semester-2/` folder:

| Windows (Command Prompt) | Linux / Mac (Terminal) |
|--------------------------|------------------------|
| `cd 04_protein_structure_analyzer` | `cd 04_protein_structure_analyzer` |
| `python src\structure_analyzer.py` | `python3 src/structure_analyzer.py` |

No external dependencies required — uses only Python 3 standard library.

## Expected Output

- Protein summary: number of atoms, residues, chains
- Extracted amino acid sequence (one-letter code)
- Residue composition table
- Backbone dihedral angles (phi/psi) per residue
- Secondary structure assignment per residue
- Center of mass coordinates
- Secondary structure composition summary
- Results saved to `output/structure_report.txt`

## Skills Demonstrated

- Parsing fixed-width column formats (PDB)
- 3D coordinate geometry and vector mathematics
- Dihedral angle calculation (atan2, cross products, dot products)
- Structural biology knowledge (Ramachandran analysis)
- Data aggregation and statistical reporting
- File I/O and report generation
