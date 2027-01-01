"""Reduced GSE99039/GPL570 excerpts with expression columns in reverse GSM order."""

from importlib import import_module
from pathlib import Path

import pytest

cohort = import_module("projects.04_ml_disease_classifier.src.cohort")
FIX = Path(__file__).parent / "fixtures"
MATRIX = FIX / "cohort.tsv"
PLATFORM = FIX / "platform.tsv"


def test_only_independent_controls_and_idiopathic_cases():
    meta = cohort.metadata(MATRIX)
    assert meta.index.tolist() == ["GSM2630758", "GSM2630759", "GSM2631312"]
    assert meta.loc["GSM2631312", "learning set"] == "TEST"
    assert meta.loc["GSM2630759", "batch"] == "01/15/08_L"


def test_probe_mapping_and_reordered_samples():
    genes, labels = cohort.load(MATRIX, PLATFORM)
    assert genes.index.equals(labels.index)
    assert labels.tolist() == [0, 1, 0]
    assert set(genes.columns) == {"MAPK1", "RFC2"}  # Ambiguous MIR4640///DDR1 excluded
    assert genes.loc["GSM2630758", "RFC2"] == 5.199
    assert genes.loc["GSM2630759", "MAPK1"] == pytest.approx((7.725 + 8.654) / 2)


def test_rejects_repeated_subject_across_partitions(tmp_path):
    duplicated = tmp_path / "duplicate.tsv"
    duplicated.write_text(MATRIX.read_text().replace("L4027", "L3012"))
    with pytest.raises(ValueError, match="one array"):
        cohort.metadata(duplicated)
