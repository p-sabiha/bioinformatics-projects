"""Shared local downloads and figure conventions for the portfolio."""

from pathlib import Path
import hashlib
import os

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry


def digest(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def fetch(url, path, sha256=None):
    """Stream to a sibling file. A partial transfer never becomes a cached input."""
    path = Path(path)
    if path.is_file() and (not sha256 or digest(path) == sha256):
        return path
    path.parent.mkdir(exist_ok=True, parents=True)
    part = path.with_suffix(path.suffix + ".part")
    retry = Retry(total=4, backoff_factor=1, status_forcelist=[429, 500, 502, 503, 504])
    with requests.Session() as session:
        session.mount("https://", HTTPAdapter(max_retries=retry))
        with session.get(url, stream=True, timeout=(20, 180)) as response:
            response.raise_for_status()
            with part.open("wb") as out:
                for chunk in response.iter_content(1024**2):
                    out.write(chunk)
    if not part.stat().st_size or (sha256 and digest(part) != sha256):
        raise ValueError(f"Check the upstream file before proceeding: {url}")
    part.replace(path)
    return path


NAVY, TEAL, CORAL, GOLD, BLUE = "#18324B", "#087E78", "#C74340", "#D69220", "#386DB2"
COLORS = [TEAL, CORAL, BLUE, GOLD, "#8054A4", "#649641", "#AD4678", "#5495A8", NAVY]


def style():
    os.environ.setdefault("MPLBACKEND", "Agg")
    import matplotlib.pyplot as plt
    from cycler import cycler

    plt.rcParams.update(
        {
            "figure.figsize": (7.6, 4.7),
            "figure.constrained_layout.use": True,
            "font.size": 10,
            "axes.titlesize": 14,
            "axes.titleweight": "bold",
            "axes.titlepad": 13,
            "axes.labelpad": 6,
            "axes.titlelocation": "left",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#BDC7CE",
            "axes.labelcolor": NAVY,
            "text.color": NAVY,
            "xtick.color": NAVY,
            "ytick.color": NAVY,
            "legend.frameon": False,
            "axes.prop_cycle": cycler(color=COLORS),
            "savefig.facecolor": "white",
        }
    )


def save(fig, path):
    import matplotlib.pyplot as plt

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150, bbox_inches="tight", pad_inches=0.18)
    plt.close(fig)
