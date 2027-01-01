"""Prepare the single human CDK2 chain and its experimentally bound SU9516."""

import subprocess
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from portfolio import fetch

STRUCTURE = "https://files.rcsb.org/download/3PY0.pdb"
PDB_SHA256 = "023763a3d85705c39fc7e4db78bbf95b167200ecf5af016e6a3b00c0240bd350"
LIGAND = "https://models.rcsb.org/v1/3py0/ligand?auth_asym_id=A&auth_seq_id=301&encoding=sdf"


def extract_chain(lines):
    """Select chain A, retaining the first of equally occupied alternate positions."""
    atoms = []
    for line in lines:
        if line.startswith("ATOM  ") and line[21] == "A" and line[16] in (" ", "A"):
            atoms.append(line[:16] + " " + line[17:])
    if not atoms:
        raise ValueError("No protein atoms in chain A")
    return atoms


def read_native(sdf, lines):
    """Check the bound SDF against the pinned crystal, including the coordinate frame."""
    # The ModelServer adds a new job identifier and timestamp to each SDF download.
    ligand = Chem.MolFromMolFile(str(sdf))
    if ligand is None or CalcMolFormula(ligand) != "C13H11N3O2":
        raise ValueError("Expected the SU9516 ligand from 3PY0")
    positions = [
        [float(line[start : start + 8]) for start in (30, 38, 46)]
        for line in lines
        if line.startswith("HETATM") and line[17:26] == "SU9 A 301"
    ]
    if len(positions) != 18 or not np.allclose(
        ligand.GetConformer().GetPositions(), positions, rtol=0, atol=0.001
    ):
        raise ValueError("SDF coordinates disagree with SU9 on chain A, residue 301")
    return ligand


def prepare(data: Path) -> tuple[Path, Chem.Mol]:
    """Return a rigid receptor and the heavy-atom crystal pose for the RMSD control."""
    crystal = fetch(STRUCTURE, data / "3PY0.pdb", PDB_SHA256)
    bound = fetch(LIGAND, data / "3PY0_SU9.sdf")
    lines = crystal.read_text().splitlines()
    ligand = read_native(bound, lines)
    with Chem.SDWriter(str(data / "native.sdf")) as writer:
        writer.write(ligand)
    pdb = data / "receptor.pdb"
    atoms = extract_chain(lines)
    pdb.write_text("\n".join(atoms) + "\nTER\nEND\n")
    pdbqt = data / "receptor.pdbqt"
    subprocess.run(
        ["obabel", str(pdb), "-O", str(pdbqt), "-p", "7.4", "-xr", "-xc"],
        check=True,
    )
    records = pdbqt.read_text().splitlines()
    if sum(line.startswith(("ATOM  ", "HETATM")) for line in records) < len(atoms):
        raise ValueError("Incomplete receptor after Open Babel preparation")
    return pdbqt, ligand
