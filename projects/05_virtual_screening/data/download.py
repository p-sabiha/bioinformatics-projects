from pathlib import Path
import sys

DATA = Path(__file__).resolve().parent
sys.path[:0] = [str(DATA.parent), str(DATA.parents[2])]
from src.receptor import prepare  # noqa: E402
from src.library import download_library  # noqa: E402


def download():
    receptor, native = prepare(DATA)
    return receptor, native, download_library(DATA)


if __name__ == "__main__":
    download()
