"""Link GENEPARK subjects, arrays and genes without learning across patients."""

import csv
import gzip
from pathlib import Path

import pandas as pd

LABELS = {"CONTROL": 0, "IPD": 1}


def _open(path):
    return gzip.open(path, "rt") if Path(path).suffix == ".gz" else Path(path).open()


def metadata(matrix):
    """GEO characteristics can shift between rows. Read key/value pairs per sample."""
    with _open(matrix) as handle:
        characteristics = []
        samples = []
        for row in csv.reader(handle, delimiter="\t"):
            if not row:
                continue
            if row[0] == "!series_matrix_table_begin":
                break
            if row[0] == "!Sample_geo_accession":
                samples = row[1:]
            if row[0] == "!Sample_characteristics_ch1":
                characteristics.append(row[1:])

    records = [
        dict(field.split(": ", 1) for field in fields if ": " in field)
        for fields in zip(*characteristics, strict=True)
    ]
    columns = ["subject_id", "disease label", "batch", "learning set"]
    info = pd.DataFrame(records, index=samples)[columns]
    keep = info.loc[info["disease label"].isin(LABELS)]
    if keep.isna().any().any() or not keep.index.is_unique or not keep.subject_id.is_unique:
        raise ValueError("Expected a unique GSM and one array per identified participant")
    return keep


def gene_map(platform):
    """Discard probes with no symbol or multiple plausible targets."""
    with _open(platform) as handle:
        for line in handle:
            if line.startswith("!platform_table_begin"):
                break
        annotation = pd.read_csv(
            handle,
            sep="\t",
            comment="!",
            quoting=csv.QUOTE_NONE,
            usecols=["ID", "Gene symbol"],
            index_col="ID",
        )
    symbols = annotation["Gene symbol"].dropna()
    return symbols.loc[~symbols.str.contains("///", regex=False)]


def load(matrix, platform):
    """Return samples × genes and aligned IPD indicators, leaving scaling to CV."""
    info = metadata(matrix)
    with _open(matrix) as handle:
        for line in handle:
            if line.startswith("!series_matrix_table_begin"):
                break
        expression = pd.read_csv(
            handle, sep="\t", index_col="ID_REF", usecols=["ID_REF", *info.index], comment="!"
        )
    # Multiple probe sets can measure one gene. Average within a single blood draw.
    symbols = gene_map(platform)
    genes = expression.loc[:, info.index].groupby(symbols).mean()
    return genes.T, info["disease label"].map(LABELS)
