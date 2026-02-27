#!/usr/bin/env python3
"""
Protein Structure Analyzer
===========================
Parses a PDB file and performs structural analysis including:
  - Amino acid sequence extraction
  - Residue composition counting
  - Backbone dihedral angle (phi/psi) calculation
  - Secondary structure assignment from dihedral angles
  - Center of mass computation
  - Comprehensive structure statistics

Author: Bioinformatics Portfolio Project
Date: 2026-02-27
"""

import math
import os
from typing import Optional


# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

# Three-letter to one-letter amino acid code mapping
AA_3TO1: dict[str, str] = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}

# Average atomic masses (daltons) for rough center-of-mass calculation
ATOM_MASS: dict[str, float] = {
    "C": 12.011, "N": 14.007, "O": 15.999, "S": 32.065, "H": 1.008,
}


# ---------------------------------------------------------------------------
# Data classes
# ---------------------------------------------------------------------------

class Atom:
    """Represents a single ATOM record from a PDB file."""

    def __init__(
        self,
        serial: int,
        name: str,
        residue_name: str,
        chain_id: str,
        residue_seq: int,
        x: float,
        y: float,
        z: float,
        occupancy: float,
        b_factor: float,
        element: str,
    ) -> None:
        self.serial = serial
        self.name = name
        self.residue_name = residue_name
        self.chain_id = chain_id
        self.residue_seq = residue_seq
        self.x = x
        self.y = y
        self.z = z
        self.occupancy = occupancy
        self.b_factor = b_factor
        self.element = element

    def coords(self) -> tuple[float, float, float]:
        """Return (x, y, z) coordinate tuple."""
        return (self.x, self.y, self.z)

    def __repr__(self) -> str:
        return (
            f"Atom({self.serial}, {self.name}, {self.residue_name} "
            f"{self.chain_id}{self.residue_seq})"
        )


class Residue:
    """A group of atoms belonging to one amino acid residue."""

    def __init__(self, name: str, seq_num: int, chain_id: str) -> None:
        self.name = name
        self.seq_num = seq_num
        self.chain_id = chain_id
        self.atoms: dict[str, Atom] = {}   # atom_name -> Atom

    def add_atom(self, atom: Atom) -> None:
        self.atoms[atom.name.strip()] = atom

    def get_atom(self, name: str) -> Optional[Atom]:
        return self.atoms.get(name)

    def one_letter(self) -> str:
        return AA_3TO1.get(self.name, "X")

    def __repr__(self) -> str:
        return f"Residue({self.name} {self.chain_id}{self.seq_num})"


# ---------------------------------------------------------------------------
# PDB parser
# ---------------------------------------------------------------------------

def parse_pdb(filepath: str) -> list[Atom]:
    """
    Parse a PDB file and return a list of Atom objects.

    PDB ATOM records are fixed-width:
      Columns  1- 6 : Record name  ("ATOM  ")
      Columns  7-11 : Atom serial number
      Columns 13-16 : Atom name
      Columns 18-20 : Residue name
      Column  22    : Chain ID
      Columns 23-26 : Residue sequence number
      Columns 31-38 : X coordinate (Angstroms)
      Columns 39-46 : Y coordinate
      Columns 47-54 : Z coordinate
      Columns 55-60 : Occupancy
      Columns 61-66 : B-factor (temperature factor)
      Columns 77-78 : Element symbol
    """
    atoms: list[Atom] = []

    with open(filepath, "r") as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue

            # Use whitespace splitting for robustness with negative coordinates
            parts = line.split()
            if len(parts) < 11:
                continue
            serial = int(parts[1])
            atom_name = parts[2]
            residue_name = parts[3]
            chain_id = parts[4]
            residue_seq = int(parts[5])
            x = float(parts[6])
            y = float(parts[7])
            z = float(parts[8])
            occupancy = float(parts[9])
            b_factor = float(parts[10])
            element = parts[11] if len(parts) > 11 else atom_name[0]

            atom = Atom(
                serial, atom_name, residue_name, chain_id,
                residue_seq, x, y, z, occupancy, b_factor, element,
            )
            atoms.append(atom)

    return atoms


# ---------------------------------------------------------------------------
# Build residue list
# ---------------------------------------------------------------------------

def build_residues(atoms: list[Atom]) -> list[Residue]:
    """Group atoms into Residue objects, preserving sequence order."""
    residues: list[Residue] = []
    seen: set[tuple[str, int]] = set()

    for atom in atoms:
        key = (atom.chain_id, atom.residue_seq)
        if key not in seen:
            seen.add(key)
            residues.append(
                Residue(atom.residue_name, atom.residue_seq, atom.chain_id)
            )
        # Add atom to the most recent residue with matching key
        for res in reversed(residues):
            if res.chain_id == atom.chain_id and res.seq_num == atom.residue_seq:
                res.add_atom(atom)
                break

    return residues


# ---------------------------------------------------------------------------
# Sequence extraction
# ---------------------------------------------------------------------------

def extract_sequence(residues: list[Residue]) -> dict[str, str]:
    """Return a dict mapping chain_id -> one-letter amino acid sequence."""
    chains: dict[str, str] = {}
    for res in residues:
        cid = res.chain_id if res.chain_id else "_"
        chains[cid] = chains.get(cid, "") + res.one_letter()
    return chains


# ---------------------------------------------------------------------------
# Residue composition
# ---------------------------------------------------------------------------

def residue_composition(residues: list[Residue]) -> dict[str, int]:
    """Count occurrences of each amino acid type."""
    counts: dict[str, int] = {}
    for res in residues:
        key = f"{res.name} ({res.one_letter()})"
        counts[key] = counts.get(key, 0) + 1
    return dict(sorted(counts.items(), key=lambda x: -x[1]))


# ---------------------------------------------------------------------------
# Vector math utilities
# ---------------------------------------------------------------------------

def vec_sub(a: tuple[float, float, float],
            b: tuple[float, float, float]) -> tuple[float, float, float]:
    """Return vector a - b."""
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def vec_cross(a: tuple[float, float, float],
              b: tuple[float, float, float]) -> tuple[float, float, float]:
    """Return cross product a x b."""
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def vec_dot(a: tuple[float, float, float],
            b: tuple[float, float, float]) -> float:
    """Return dot product a . b."""
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def vec_norm(a: tuple[float, float, float]) -> float:
    """Return the Euclidean norm of vector a."""
    return math.sqrt(vec_dot(a, a))


def dihedral_angle(
    p1: tuple[float, float, float],
    p2: tuple[float, float, float],
    p3: tuple[float, float, float],
    p4: tuple[float, float, float],
) -> float:
    """
    Calculate the dihedral angle defined by four points (p1-p2-p3-p4).

    The dihedral angle is the angle between the planes defined by
    (p1, p2, p3) and (p2, p3, p4).

    Algorithm:
      1. Compute bond vectors: b1 = p2-p1, b2 = p3-p2, b3 = p4-p3
      2. Compute normal vectors to each plane: n1 = b1 x b2, n2 = b2 x b3
      3. Compute the angle using atan2 for correct quadrant:
         angle = atan2( (n1 x n2) . b2_hat, n1 . n2 )

    Returns the angle in degrees, range [-180, 180].
    """
    b1 = vec_sub(p2, p1)
    b2 = vec_sub(p3, p2)
    b3 = vec_sub(p4, p3)

    # Normal vectors to the two planes
    n1 = vec_cross(b1, b2)
    n2 = vec_cross(b2, b3)

    # Normalize b2 for the atan2 calculation
    b2_norm = vec_norm(b2)
    if b2_norm == 0:
        return 0.0

    # m1 = n1 x (b2 / |b2|)
    b2_hat = (b2[0] / b2_norm, b2[1] / b2_norm, b2[2] / b2_norm)
    m1 = vec_cross(n1, b2_hat)

    # x = n1 . n2,  y = m1 . n2
    x = vec_dot(n1, n2)
    y = vec_dot(m1, n2)

    return math.degrees(math.atan2(y, x))


# ---------------------------------------------------------------------------
# Backbone dihedral angles (phi, psi)
# ---------------------------------------------------------------------------

def compute_dihedrals(
    residues: list[Residue],
) -> list[tuple[Residue, Optional[float], Optional[float]]]:
    """
    Compute phi and psi backbone dihedral angles for each residue.

    Phi (φ): C(i-1) - N(i) - CA(i) - C(i)
        Defined for residues 2..N (first residue has no preceding C).

    Psi (ψ): N(i) - CA(i) - C(i) - N(i+1)
        Defined for residues 1..N-1 (last residue has no following N).

    Returns a list of (residue, phi_or_None, psi_or_None).
    """
    results: list[tuple[Residue, Optional[float], Optional[float]]] = []

    for i, res in enumerate(residues):
        n_atom = res.get_atom("N")
        ca_atom = res.get_atom("CA")
        c_atom = res.get_atom("C")

        if not (n_atom and ca_atom and c_atom):
            results.append((res, None, None))
            continue

        # --- Phi angle ---
        phi: Optional[float] = None
        if i > 0:
            prev_c = residues[i - 1].get_atom("C")
            if prev_c and prev_c.chain_id == res.chain_id:
                phi = dihedral_angle(
                    prev_c.coords(), n_atom.coords(),
                    ca_atom.coords(), c_atom.coords(),
                )

        # --- Psi angle ---
        psi: Optional[float] = None
        if i < len(residues) - 1:
            next_n = residues[i + 1].get_atom("N")
            if next_n and next_n.chain_id == res.chain_id:
                psi = dihedral_angle(
                    n_atom.coords(), ca_atom.coords(),
                    c_atom.coords(), next_n.coords(),
                )

        results.append((res, phi, psi))

    return results


# ---------------------------------------------------------------------------
# Secondary structure assignment
# ---------------------------------------------------------------------------

def assign_secondary_structure(phi: Optional[float],
                                psi: Optional[float]) -> str:
    """
    Assign secondary structure based on backbone dihedral angles.

    This is a simplified classification based on Ramachandran regions:
      - Alpha-helix:  phi in [-120, -20] and psi in [-80, -10]
      - Beta-sheet:   phi in [-180, -60] and psi in [60, 180]
      - Left-handed helix: phi in [30, 90] and psi in [0, 60]
      - Other/coil:   everything else

    Real secondary structure assignment (DSSP) uses hydrogen bond patterns,
    but angle-based assignment is a useful educational approximation.
    """
    if phi is None or psi is None:
        return "Coil"

    if -120 <= phi <= -20 and -80 <= psi <= -10:
        return "Alpha-helix"
    elif -180 <= phi <= -60 and 60 <= psi <= 180:
        return "Beta-sheet"
    elif 30 <= phi <= 90 and 0 <= psi <= 60:
        return "Left-helix"
    else:
        return "Coil"


# ---------------------------------------------------------------------------
# Center of mass
# ---------------------------------------------------------------------------

def compute_center_of_mass(
    atoms: list[Atom],
) -> tuple[float, float, float]:
    """
    Calculate the center of mass of all atoms.

    COM = Σ(mi * ri) / Σ(mi)

    Uses standard atomic masses; defaults to carbon mass if element is unknown.
    """
    total_mass = 0.0
    wx, wy, wz = 0.0, 0.0, 0.0

    for atom in atoms:
        mass = ATOM_MASS.get(atom.element, 12.011)
        total_mass += mass
        wx += mass * atom.x
        wy += mass * atom.y
        wz += mass * atom.z

    if total_mass == 0:
        return (0.0, 0.0, 0.0)

    return (wx / total_mass, wy / total_mass, wz / total_mass)


# ---------------------------------------------------------------------------
# Chain information
# ---------------------------------------------------------------------------

def chain_info(residues: list[Residue]) -> dict[str, int]:
    """Return a dict of chain_id -> residue count."""
    chains: dict[str, int] = {}
    for res in residues:
        cid = res.chain_id if res.chain_id else "_"
        chains[cid] = chains.get(cid, 0) + 1
    return chains


# ---------------------------------------------------------------------------
# Report generation
# ---------------------------------------------------------------------------

def generate_report(
    pdb_path: str,
    atoms: list[Atom],
    residues: list[Residue],
    sequences: dict[str, str],
    composition: dict[str, int],
    dihedrals: list[tuple[Residue, Optional[float], Optional[float]]],
    com: tuple[float, float, float],
    chains: dict[str, int],
) -> str:
    """Generate a comprehensive text report of the structure analysis."""
    lines: list[str] = []

    lines.append("=" * 70)
    lines.append("       PROTEIN STRUCTURE ANALYSIS REPORT")
    lines.append("=" * 70)
    lines.append(f"\nInput file : {os.path.basename(pdb_path)}")
    lines.append(f"Total atoms: {len(atoms)}")
    lines.append(f"Residues   : {len(residues)}")
    lines.append(f"Chains     : {len(chains)}")

    # --- Chain info ---
    lines.append("\n--- Chain Information ---")
    for cid, count in chains.items():
        lines.append(f"  Chain {cid}: {count} residues")

    # --- Sequence ---
    lines.append("\n--- Amino Acid Sequence ---")
    for cid, seq in sequences.items():
        lines.append(f"  Chain {cid} ({len(seq)} residues):")
        # Print in blocks of 10, 60 per line
        for start in range(0, len(seq), 60):
            chunk = seq[start:start + 60]
            formatted = " ".join(
                chunk[j:j + 10] for j in range(0, len(chunk), 10)
            )
            lines.append(f"    {start + 1:>4d}  {formatted}")

    # --- Residue composition ---
    lines.append("\n--- Residue Composition ---")
    lines.append(f"  {'Residue':<12} {'Count':>5}  {'Percentage':>8}")
    lines.append(f"  {'-' * 12} {'-' * 5}  {'-' * 8}")
    total_res = len(residues)
    for name, count in composition.items():
        pct = 100.0 * count / total_res if total_res > 0 else 0
        lines.append(f"  {name:<12} {count:>5}  {pct:>7.1f}%")

    # --- Dihedral angles and secondary structure ---
    lines.append("\n--- Backbone Dihedral Angles & Secondary Structure ---")
    lines.append(
        f"  {'Res#':>4} {'Residue':<5} {'Phi':>8} {'Psi':>8}  {'Structure':<12}"
    )
    lines.append(f"  {'-' * 4} {'-' * 5} {'-' * 8} {'-' * 8}  {'-' * 12}")

    ss_counts: dict[str, int] = {}
    for res, phi, psi in dihedrals:
        phi_str = f"{phi:>8.1f}" if phi is not None else "     ---"
        psi_str = f"{psi:>8.1f}" if psi is not None else "     ---"
        ss = assign_secondary_structure(phi, psi)
        ss_counts[ss] = ss_counts.get(ss, 0) + 1
        lines.append(
            f"  {res.seq_num:>4} {res.name:<5} {phi_str} {psi_str}  {ss:<12}"
        )

    # --- Secondary structure summary ---
    lines.append("\n--- Secondary Structure Summary ---")
    for ss_type, count in sorted(ss_counts.items()):
        pct = 100.0 * count / total_res if total_res > 0 else 0
        lines.append(f"  {ss_type:<15} {count:>3} residues ({pct:>5.1f}%)")

    # --- Center of mass ---
    lines.append("\n--- Center of Mass ---")
    lines.append(f"  X = {com[0]:>8.3f} A")
    lines.append(f"  Y = {com[1]:>8.3f} A")
    lines.append(f"  Z = {com[2]:>8.3f} A")

    # --- Average B-factor ---
    avg_b = sum(a.b_factor for a in atoms) / len(atoms) if atoms else 0
    lines.append(f"\n--- Average B-factor ---")
    lines.append(f"  {avg_b:.2f}")

    lines.append("\n" + "=" * 70)
    lines.append("  End of Report")
    lines.append("=" * 70)

    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    """Run the protein structure analysis pipeline."""
    # Resolve paths relative to this script's location
    script_dir = os.path.dirname(os.path.abspath(__file__))
    project_dir = os.path.dirname(script_dir)
    pdb_path = os.path.join(project_dir, "data", "sample_protein.pdb")
    output_path = os.path.join(project_dir, "output", "structure_report.txt")

    # Ensure output directory exists
    os.makedirs(os.path.dirname(output_path), exist_ok=True)

    print("Protein Structure Analyzer")
    print("-" * 40)
    print(f"Reading PDB file: {pdb_path}\n")

    # Step 1: Parse PDB file
    atoms = parse_pdb(pdb_path)
    print(f"  Parsed {len(atoms)} ATOM records.")

    # Step 2: Build residue objects
    residues = build_residues(atoms)
    print(f"  Built {len(residues)} residues.")

    # Step 3: Extract sequences
    sequences = extract_sequence(residues)
    for cid, seq in sequences.items():
        print(f"  Chain {cid} sequence: {seq}")

    # Step 4: Residue composition
    composition = residue_composition(residues)

    # Step 5: Chain information
    chains = chain_info(residues)
    print(f"  Chains found: {list(chains.keys())}")

    # Step 6: Compute dihedral angles
    dihedrals = compute_dihedrals(residues)
    valid_angles = sum(1 for _, phi, psi in dihedrals if phi and psi)
    print(f"  Computed dihedral angles for {valid_angles} residues.")

    # Step 7: Compute center of mass
    com = compute_center_of_mass(atoms)
    print(f"  Center of mass: ({com[0]:.2f}, {com[1]:.2f}, {com[2]:.2f})")

    # Step 8: Generate and save report
    report = generate_report(
        pdb_path, atoms, residues, sequences,
        composition, dihedrals, com, chains,
    )

    with open(output_path, "w") as fh:
        fh.write(report)

    print(f"\n  Full report saved to: {output_path}")
    print("\n" + "=" * 40)
    print("Preview of report:\n")
    print(report)


if __name__ == "__main__":
    main()
