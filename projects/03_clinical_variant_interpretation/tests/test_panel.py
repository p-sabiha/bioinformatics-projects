"""Exercise BRCA1 consequence parsing and the point screen on matched archive records."""

from importlib import import_module
from pathlib import Path

import pandas as pd
import pytest

source = "projects.03_clinical_variant_interpretation.src"
panel = import_module(f"{source}.panel").panel
classify = import_module(f"{source}.criteria").classify
FIXTURES = Path(__file__).parent / "fixtures"


@pytest.fixture(scope="module")
def alleles():
    matched = panel(FIXTURES / "clinvar_mane.tsv.gz", FIXTURES / "gnomad_mane.tsv.gz")
    return matched.set_index("variation_id", verify_integrity=True)


def test_loftee_and_nmd_are_separate(alleles):
    terminal = alleles.loc["55601"]
    assert terminal.hgvsp == "NP_009225.1:p.Arg1835Ter"
    assert terminal.loftee == "HC" and terminal.nmd_50bp == "FAIL"
    assert terminal.dist_last_exon == -35
    assert alleles.loc["55546", "nmd_50bp"] == "PASS"
    assert pd.isna(alleles.loc["55546", "max_faf95"])


def test_same_amino_acid_without_expert_pathogenic_comparator(alleles):
    pair = alleles.loc[["865710", "55325"]]
    assert pair.hgvsc.nunique() == 2 and pair.hgvsp.nunique() == 1
    assert pair.revel.tolist() == [0.416, 0.426]
    assert pair.spliceai_ds_max.max() == pytest.approx(0.01)
    assert not pair.ps1.any() and pair.ps1_partner.eq("").all()


def test_stop_gained_screen_requires_predicted_nmd(alleles):
    screened = classify(alleles)
    assert screened.loc["55546", "codes"] == "PVS1"
    assert screened.loc["55546", "tier"] == "Likely pathogenic"
    assert screened.loc["55601", "codes"] == "None"
    assert screened.loc["55601", "tier"] == "VUS"
