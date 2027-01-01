"""Eight projected records from the CDK2 IC50 page fetched by src.library."""

from importlib import import_module
import json
from pathlib import Path

library = import_module("projects.05_virtual_screening.src.library").library
ROWS = json.loads((Path(__file__).parent / "fixtures" / "ic50.json").read_text())


def test_binding_and_weak_classes():
    rows = library(ROWS)
    by_id = {row["id"]: row for row in rows}
    assert len(rows) == len(by_id) == 4
    assert by_id["CHEMBL101311"]["group"] == "candidate"  # Exactly 1,000 nM
    assert by_id["CHEMBL101052"]["group"] == "decoy"
    assert by_id["CHEMBL102047"]["ic50_nm"] == 33000  # Median of 32,000 and 34,000


def test_excluded_rows():
    retained = {row["id"] for row in library(ROWS)}
    assert "CHEMBL86066" not in retained  # Falls in the gap between classes
    assert "CHEMBL29197" not in retained  # ChEMBL validity warning
    assert "CHEMBL498659" not in retained  # Multicomponent structure
