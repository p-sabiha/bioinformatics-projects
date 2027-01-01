"""3PY0 Cys118 and SU9 A301 records, plus the bound ModelServer ligand written by RDKit."""

from importlib import import_module
from pathlib import Path

import pytest
from rdkit import Chem

receptor = import_module("projects.05_virtual_screening.src.receptor")
FIX = Path(__file__).parent / "fixtures"
RECORDS = (FIX / "3py0_excerpt.pdb").read_text().splitlines()


def test_chain_excludes_ligand_and_second_alternate():
    atoms = receptor.extract_chain(RECORDS)
    assert [int(atom[6:11]) for atom in atoms] == [906, 907, 908, 909, 910, 912]
    assert all(atom[16] == " " for atom in atoms)
    with pytest.raises(ValueError, match="No protein"):
        receptor.extract_chain([atom for atom in RECORDS if atom.startswith("HETATM")])


def test_bound_pose_preserves_bond_orders_and_coordinates():
    mol = receptor.read_native(FIX / "su9.sdf", RECORDS)
    assert mol.GetNumHeavyAtoms() == 18
    assert mol.GetConformer().Is3D()
    assert Chem.MolToSmiles(mol) == "COc1ccc2c(c1)/C(=C/c1cnc[nH]1)C(=O)N2"
    with pytest.raises(ValueError, match="coordinates"):
        receptor.read_native(FIX / "su9.sdf", RECORDS[:-1])
