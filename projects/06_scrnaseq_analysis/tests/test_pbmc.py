"""Offline tests on projected rows from the PBMC3k QC and marker tables."""

from importlib import import_module
from pathlib import Path

import pandas as pd
import pytest

keep_barcodes = import_module("projects.06_scrnaseq_analysis.src.analysis").keep_barcodes
annotate = import_module("projects.06_scrnaseq_analysis.src.annotation").annotate
summarize = import_module("projects.06_scrnaseq_analysis.src.annotation").summarize

FIX = Path(__file__).parent / "fixtures"


def test_quality_filters_catch_distinct_failures():
    obs = pd.read_csv(FIX / "qc_excerpt.csv", index_col="barcode")
    mask = keep_barcodes(obs)
    assert mask.loc["AAACATACAACCAC-1"]
    assert not mask.loc["ACCCACTGGTTCAG-1"]  # Low UMI count
    assert not mask.loc["AGTCTTACTTCGGA-1"]  # Low gene diversity
    assert not mask.loc["ACGAACTGGCTATG-1"]  # Unusually high diversity
    assert not mask.loc["AAAGATCTGGGCAA-1"]  # 5.93% mitochondrial
    assert keep_barcodes(obs, max_mt=6).sum() == 2


def test_marker_combinations():
    evidence = pd.read_csv(FIX / "nk_and_t.csv", dtype={"cluster": str})
    assert annotate(evidence) == {"5": "Natural killer", "6": "Cytotoxic T"}
    with pytest.raises(ValueError, match="incomplete"):
        annotate(evidence.iloc[1:])


def test_proportions_use_every_retained_barcode():
    cells = pd.read_csv(FIX / "cell_labels.csv", index_col="barcode")
    report = summarize(cells)
    assert report.cells.sum() == len(cells)
    assert report.loc["Cytotoxic T", "percent"] == pytest.approx(300 / 11)
    assert report.percent.sum() == pytest.approx(100)
