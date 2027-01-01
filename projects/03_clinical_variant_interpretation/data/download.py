"""Download complete BGZF blocks around BRCA1 from pinned GRCh38 releases."""

from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import sleep

import requests

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from portfolio import digest  # noqa: E402

DATA = Path(__file__).resolve().parent
CLINVAR = (
    "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/archive_2.0/2025/clinvar_20251221.vcf.gz"
)
GNOMAD = (
    "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/exomes/"
    "gnomad.exomes.v4.1.sites.chr17.vcf.bgz"
)


def fetch_blocks(url, path, start, end, total, sha256):
    """Check the inclusive range before streaming. Retry interrupted transfers from scratch."""
    if path.is_file() and digest(path) == sha256:
        return path
    headers = {"Range": f"bytes={start}-{end}", "Accept-Encoding": "identity"}
    expected = f"bytes {start}-{end}/{total}"
    with TemporaryDirectory(dir=path.parent) as temp:
        part = Path(temp) / path.name
        for attempt in range(4):
            try:
                with requests.get(url, headers=headers, stream=True, timeout=(20, 180)) as response:
                    response.raise_for_status()
                    received = response.headers.get("Content-Range")
                    if response.status_code != 206 or received != expected:
                        raise ValueError(f"Expected HTTP 206 and {expected} from {url}")
                    with part.open("wb") as out:
                        for chunk in response.iter_content(1024**2):
                            out.write(chunk)
                if part.stat().st_size != end - start + 1 or digest(part) != sha256:
                    raise ValueError(f"Wrong size or SHA-256 for {path.name}. Check the release.")
                part.replace(path)
                return path
            except requests.RequestException as error:
                if error.response is not None and error.response.status_code not in (
                    408,
                    429,
                    500,
                    502,
                    503,
                    504,
                ):
                    raise
                if attempt == 3:
                    raise
                sleep(2**attempt)


def download() -> tuple[Path, Path]:
    # Offsets come from the release-specific tabix indexes. BGZF block boundaries
    # can cut through VCF rows, so the reader still checks chromosome and position.
    clinvar = fetch_blocks(
        CLINVAR,
        DATA / "clinvar.bgz",
        146_057_516,
        146_924_312,
        181_881_189,
        "af9bbf5ed0bd3a3019bc709e33d0a4f25eae2a75e288e8b91fc51210769c5485",
    )
    gnomad = fetch_blocks(
        GNOMAD,
        DATA / "gnomad.bgz",
        6_175_437_716,
        6_210_642_439,
        12_017_042_594,
        "e4cf04f08dfa8c6ed7ed07f9e3a49ad491e860ea0d72fad9244969b4104976f2",
    )
    return clinvar, gnomad


if __name__ == "__main__":
    download()
