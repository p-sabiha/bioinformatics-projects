"""Fetch the processed GENEPARK array matrix and its probe-to-gene map."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from portfolio import fetch  # noqa: E402

HERE = Path(__file__).resolve().parent
GEO = "https://ftp.ncbi.nlm.nih.gov/geo/"


def download():
    matrix = fetch(
        GEO + "series/GSE99nnn/GSE99039/matrix/GSE99039_series_matrix.txt.gz",
        HERE / "GSE99039_series_matrix.txt.gz",
        "197b7272a8a5040c2843cbefd44f8bd43e9b7820562732d5b1ffd30841bfcb50",
    )
    platform = fetch(
        GEO + "platforms/GPLnnn/GPL570/annot/GPL570.annot.gz",
        HERE / "GPL570.annot.gz",
        "d7cd44352127b1e34f3a720ebea86093ef255a38f1612a85a2962b71bde8f394",
    )
    return matrix, platform


def parkinson_genes():
    library = fetch(
        "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=KEGG_2021_Human",
        HERE / "KEGG.gmt",
        "566763b3402ee1f06612cc48b57e2a0f3f92a9a9e7d1871cc2da9f940e2d609a",
    )
    for line in library.read_text().splitlines():
        term, _, *genes = line.split("\t")
        if term == "Parkinson disease":
            return set(genes)
    raise ValueError("Parkinson pathway absent")


if __name__ == "__main__":
    download()
    parkinson_genes()
