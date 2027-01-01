"""Verify the PBMC3k file before Scanpy opens it from its local cache."""

from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from portfolio import fetch  # noqa: E402

URL = "https://falexwolf.de/data/pbmc3k_raw.h5ad"
SHA256 = "89a96f1beaa2dd83a687666d3f19a4513ac27a2a2d12581fcd77afed7ea653a1"


def download():
    import scanpy as sc

    fetch(URL, HERE / "pbmc3k_raw.h5ad", SHA256)
    sc.settings.datasetdir = HERE
    cells = sc.datasets.pbmc3k()
    if (
        cells.shape != (2700, 32738)
        or not cells.obs_names.is_unique
        or not cells.var_names.is_unique
    ):
        raise ValueError("Unexpected PBMC3k dimensions or duplicate identifiers")
    return cells


if __name__ == "__main__":
    print(download())
