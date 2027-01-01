"""Real normalized rows at eight positions from the paired workflow and GIAB VCFs."""

from importlib import import_module
from pathlib import Path

import pytest

compare = import_module("projects.02_variant_calling_nextflow.src.variants").compare
read_calls = import_module("projects.02_variant_calling_nextflow.src.variants").read_calls
spectrum = import_module("projects.02_variant_calling_nextflow.src.variants").spectrum
variant_kind = import_module("projects.02_variant_calling_nextflow.src.variants").variant_kind

FIX = Path(__file__).parent / "fixtures"


def test_normalised_alleles_and_effects():
    calls = read_calls(FIX / "annotated.tsv")
    assert calls.index.is_unique
    assert set(calls.kind) == {"Transition", "Transversion", "Insertion", "Deletion"}
    missense = calls.loc[("chr22", 16591593, "A", "G")]
    assert (missense.genotype, missense.gene, missense.effect) == (
        "1/1",
        "CCT8L2",
        "missense_variant",
    )
    assert float(missense.quality) > 200
    assert int(missense.depth) == 54


def test_indels_excluded_from_transition_ratio():
    calls = read_calls(FIX / "annotated.tsv")
    assert spectrum(calls) == (3, 2, 1.5)
    assert spectrum(calls[calls.kind == "Transition"]) == (3, 0, None)
    with pytest.raises(ValueError, match="distinct DNA"):
        variant_kind(calls.index[0][2], calls.index[0][2])


def test_shared_alleles_and_genotype_agreement_are_different():
    calls = read_calls(FIX / "annotated.tsv")
    truth = read_calls(FIX / "giab.tsv")
    score = compare(calls, truth)
    assert score["shared"] == 6
    assert score["shared_genotype"] == 4
    assert score["giab_only"] == score["called_only"] == 1
    assert score["called"] == score["shared"] + score["called_only"]


def test_teaching_export_is_a_site_only_vcf(tmp_path):
    export = import_module("projects.02_variant_calling_nextflow.src.variants").export_sites
    path = tmp_path / "sites.vcf"
    export(FIX / "annotated.tsv", path)
    rows = [line.split("\t") for line in path.read_text().splitlines()]
    assert len(rows) == 8
    assert rows[0][-1] == "INFO"
    assert all(len(row) == 8 for row in rows)
    for row in rows[1:]:
        assert row[7].startswith("ANN=") and ";" not in row[7] and "," not in row[7]
        assert row[2] == row[5] == row[6] == "."
