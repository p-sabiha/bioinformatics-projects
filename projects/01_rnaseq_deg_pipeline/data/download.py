from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE.parents[2])]
from portfolio import fetch  # noqa: E402
from src.enrichment import download_libraries  # noqa: E402

BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE104nnn/GSE104836/"


def download():
    counts = fetch(
        BASE + "suppl/GSE104836_gene_exp.txt.gz",
        HERE / "counts.tsv.gz",
        "9f0d49e7240a67eddd54fa9c877ab3093b632175cfe7cbd84ac8a22662b1e6c1",
    )
    meta = fetch(
        BASE + "matrix/GSE104836_series_matrix.txt.gz",
        HERE / "series.tsv.gz",
        "f551e5ad0ed7a66a24151197b48946e4bc31723f947dd086340d77241b48c893",
    )
    download_libraries(HERE)
    return counts, meta


if __name__ == "__main__":
    download()
