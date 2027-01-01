from importlib import import_module
from pathlib import Path

import pandas as pd
import pytest
from rdkit import Chem

screen = import_module("projects.05_virtual_screening.src.screen")
validation = import_module("projects.05_virtual_screening.src.validation")
fixtures = Path(__file__).parent / "fixtures"
tables = Path(__file__).parents[1] / "results" / "tables"


def test_su9_chemistry_and_fixed_frame():
    native = Chem.MolFromMolFile(str(fixtures / "su9.sdf"))
    docked = Chem.MolFromMolFile(str(fixtures / "redocked.sdf"))
    row = screen.descriptors(native)
    assert screen.lipinski(row)
    assert row["mw"] == pytest.approx(241.25, abs=0.05)
    assert row["donors"] == 2
    assert screen.rmsd(native, native) == pytest.approx(0)
    assert screen.rmsd(native, docked) == pytest.approx(1.256, abs=0.001)


def test_mmff_status_for_control_and_all_scored_compounds(tmp_path):
    native = Chem.MolFromMolFile(str(fixtures / "su9.sdf"))
    status = screen.embed(Chem.MolToSmiles(native), tmp_path / "control.pdbqt")
    assert status["mmff_code"] == 0 and status["mmff_status"] == "Converged"
    records = pd.read_csv(tables / "preparation.csv").set_index("id", verify_integrity=True)
    scores = pd.read_csv(tables / "screen.csv")
    assert set(records.index) == set(scores.id) | {"SU9"}
    assert records.mmff_status.equals(records.mmff_code.map(screen.MMFF_STATUS))


def test_rotatable_bond_control_rewards_fewer_bonds_and_splits_ties():
    scores = pd.read_csv(tables / "screen.csv")
    candidates = scores.loc[scores.group == "candidate", "rotatable"]
    comparators = scores.loc[scores.group == "decoy", "rotatable"]
    credit = sum((a < b) + 0.5 * (a == b) for a in candidates for b in comparators)
    checks = validation.controls(scores).set_index("measure")
    result = checks.loc["ROC AUC by fewer rotatable bonds (post hoc)"]
    assert result.observed == pytest.approx(credit / (len(candidates) * len(comparators)))
    assert result.baseline == 0.5
