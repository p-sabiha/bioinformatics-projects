"""Reduced rows from the pinned ClinVar and gnomAD downloads.

The fixtures keep the eight VCF columns and only the relevant INFO keys. The
matching reference rows retain the original chromosome prefixes and filter tags.
"""

from importlib import import_module
from pathlib import Path

import pandas as pd
import pytest

annotate = import_module("projects.03_clinical_variant_interpretation.src.evidence").annotate
clinical = import_module("projects.03_clinical_variant_interpretation.src.evidence").clinical
frequency_band = import_module(
    "projects.03_clinical_variant_interpretation.src.evidence"
).frequency_band

FIX = Path(__file__).parent / "fixtures"
CLINVAR = FIX / "clinvar.tsv.gz"
GNOMAD = FIX / "gnomad.tsv.gz"


@pytest.fixture(scope="module")
def alleles():
    return annotate(CLINVAR, GNOMAD).set_index("variation_id", verify_integrity=True)


def test_filter_and_match_by_alt_as_well_as_position(alleles):
    assert ("17", 43045680, "A", "T") not in clinical(CLINVAR)  # stop_lost
    pair = alleles.loc[alleles.pos == 43045685].set_index("alt")
    assert pair["evidence"].to_dict() == {"A": "Below BS1", "C": "No match"}
    assert pair.loc["A", "af"] == pytest.approx(7 / 1461434)
    assert pd.isna(pair.loc["C", "af"])


def test_qc_and_missing_values_take_precedence_over_frequency(alleles):
    unavailable = alleles.loc["231744"]
    assert unavailable.af > 0 and pd.isna(unavailable.max_faf95)
    assert unavailable.evidence == "FAF unavailable"
    failed = alleles.loc["41833"]
    assert failed.max_faf95 > 0.0001 and failed.evidence == "Failed QC"


def test_filtering_frequency_and_clinvar_disagreement_are_independent(alleles):
    south_asian = alleles.loc["183951"]
    assert south_asian.af_sas == pytest.approx(52 / 86144)
    assert south_asian.group == "sas" and south_asian.evidence == "BS1 strong range"
    conflict = alleles.loc["37659"]
    assert conflict.evidence == "BA1 range"
    assert conflict.clinvar == "Conflicting_classifications_of_pathogenicity"


def test_published_lower_bounds_are_inclusive():
    # ClinGen ENIGMA 2024, table 1. These are decision boundaries, not sample rows.
    assert frequency_band("PASS", 0.00002) == "BS1 supporting range"
    assert frequency_band("PASS", 0.0001) == "BS1 strong range"
    assert frequency_band("PASS", 0.001) == "BA1 range"


@pytest.mark.parametrize("source", [CLINVAR, GNOMAD])
def test_duplicate_records_cannot_silently_overwrite_matches(source, tmp_path):
    doubled = tmp_path / source.name
    doubled.write_bytes(source.read_bytes() * 2)
    files = (doubled, GNOMAD) if source == CLINVAR else (CLINVAR, doubled)
    with pytest.raises(ValueError, match="Repeated"):
        annotate(*files)


def test_derived_vcf_has_sites_only(alleles, tmp_path):
    write_vcf = import_module("projects.03_clinical_variant_interpretation.src.report").write_vcf

    output = tmp_path / "review.vcf"
    write_vcf(alleles.reset_index(), output)
    rows = [r.split("\t") for r in output.read_text().splitlines() if not r.startswith("#")]
    assert len(rows) == len(alleles)
    assert all(len(row) == 8 and "FREQ_BAND=" in row[7] for row in rows)
    conflict = next(r for r in rows if r[2] == "37659")
    assert "FREQ_BAND=BA1_range" in conflict[-1]
    assert "CV_CLASS=Conflicting_classifications_of_pathogenicity" in conflict[-1]
