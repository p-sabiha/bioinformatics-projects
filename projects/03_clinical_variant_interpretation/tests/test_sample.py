"""Exercise the actual project 02 export and short aligned database excerpts."""

from importlib import import_module
from pathlib import Path

import pandas as pd
import pytest

source = "projects.03_clinical_variant_interpretation.src"
sample = import_module(f"{source}.sample")
rules = import_module(f"{source}.criteria")
FIXTURES = Path(__file__).parent / "fixtures"
SITES = Path(__file__).parents[2] / "02_variant_calling_nextflow/results/tables/teaching_sites.vcf"


@pytest.fixture(scope="module")
def subset():
    hits = sample.annotate_sample(
        SITES, FIXTURES / "clinvar22.tsv.gz", FIXTURES / "gnomad22.tsv.gz"
    )
    return rules.classify(hits).set_index(["pos", "ref", "alt"], verify_integrity=True)


def test_ann_and_full_key(subset):
    assert len(subset) == 99
    assert subset.index.get_level_values("pos").nunique() == 97
    change = subset.loc[16591593, "A", "G"]
    assert change.hgvsp == "p.Trp320Arg" and change.gene == "CCT8L2"
    assert change.revel == pytest.approx(0.12)
    missing = subset.loc[16584662, "C", "A"]
    assert pd.isna(missing.af)
    assert missing.codes == "None" and missing.tier == "VUS"


def test_frequency_cannot_override_mask(subset):
    rare = subset.loc[16584661, "G", "A"]
    assert rare.rare and rare.segdup
    assert rare.af == pytest.approx(12 / 118880, rel=1e-5)
    assert rare.tier == "VUS" and rare.points == 0
    common = subset.loc[16583050, "CT", "C"]
    assert common.codes == "BA1" and common.tier == "Benign"
    assert common.group_an >= 2000
    assert "Failed gnomAD QC" in subset.loc[16597383].status.values


def test_point_boundaries_and_conflicts():
    assert [rules.tier(x) for x in (10, 6, 5, -2, -7)] == rules.TIERS
    assert rules.tier(-1) == rules.tier(0) == "VUS"
    assert rules.tier(7, conflict=True) == "VUS"
