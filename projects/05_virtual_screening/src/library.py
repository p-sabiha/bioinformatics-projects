"""Build a retrospective CDK2 screen from measured ChEMBL binding assays."""

from collections import defaultdict
import json
from math import isfinite
from pathlib import Path
from statistics import median

from portfolio import fetch

BASE = "https://www.ebi.ac.uk/chembl/api/data/"
QUERY = (
    "activity.json?target_chembl_id=CHEMBL301&standard_type=IC50&standard_units=nM"
    "&standard_relation=%3D&assay_type=B&limit=1000"
    "&only=activity_id,molecule_chembl_id,canonical_smiles,standard_value,standard_relation,"
    "standard_type,standard_units,target_chembl_id,assay_type,data_validity_comment&offset=0"
)


def library(records):
    """Use only compounds whose unflagged measurements agree on a potency class."""
    values = defaultdict(list)
    structures = {}
    for row in records:
        if (
            row["target_chembl_id"] != "CHEMBL301"
            or row["assay_type"] != "B"
            or row["standard_type"] != "IC50"
            or row["standard_units"] != "nM"
            or row["standard_relation"] != "="
            or row["data_validity_comment"]
        ):
            continue
        identifier = row["molecule_chembl_id"]
        smiles = row["canonical_smiles"]
        if not identifier or not smiles or "." in smiles or row["standard_value"] is None:
            continue
        value = float(row["standard_value"])
        if isfinite(value) and value > 0:
            structures[identifier] = smiles
            values[identifier].append(value)

    selected = []
    for identifier, measurements in values.items():
        if max(measurements) <= 1000:
            group = "candidate"
        elif min(measurements) >= 10000:
            group = "decoy"
        else:
            continue
        selected.append(
            dict(
                id=identifier,
                smiles=structures[identifier],
                group=group,
                ic50_nm=median(measurements),
            )
        )
    return selected


def download_library(data: Path):
    """Verify the target and take a fixed page of 1,000 exact IC50 records."""
    target = fetch(BASE + "target/CHEMBL301.json", data / "CHEMBL301.json")
    info = json.loads(target.read_text())
    if (
        info["target_chembl_id"] != "CHEMBL301"
        or info["organism"] != "Homo sapiens"
        or info["pref_name"] != "Cyclin-dependent kinase 2"
        or info["target_type"] != "SINGLE PROTEIN"
    ):
        raise ValueError("Expected human CDK2")
    page = fetch(
        BASE + QUERY,
        data / "ic50.json",
        "cb94f94aa4245b79210c553f6d818d836cc3cc9a50dec9993b7878eaa67eed84",
    )
    return library(json.loads(page.read_text())["activities"])
