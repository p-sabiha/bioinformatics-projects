"""Indexed GRCh38 reference slices for the chromosome 22 variant-calling exercise."""

from pathlib import Path

from portfolio import digest

CLINVAR22 = (
    "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/archive_2.0/2025/clinvar_20251221.vcf.gz"
)
GNOMAD22 = (
    "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/genomes/"
    "gnomad.genomes.v4.1.sites.chr22.vcf.bgz"
)

# Inclusive compressed byte ranges from each release's .tbi index, expanded to
# complete BGZF blocks. Keep matching records only in chr22:16570000-16610000.
REGIONS = (
    (
        "clinvar22.bgz",
        CLINVAR22,
        170_336_354,
        170_341_844,
        181_881_189,
        "8d864c417fc3face1086253b7fdbfb7b499e8e44ffe60ff3a420bfcc7a9cbd6e",
    ),
    (
        "gnomad22.bgz",
        GNOMAD22,
        1_043_311_111,
        1_057_305_692,
        8_731_339_280,
        "c8b3781a51de644aa3855e16522dff9e3e410273ae6eed5d117d160a20e8bd05",
    ),
)


def download_regions(data_dir: Path, fetch_blocks) -> tuple[Path, Path]:
    """Return the cached ClinVar and gnomAD genome slices in that order."""
    data_dir = Path(data_dir)
    data_dir.mkdir(parents=True, exist_ok=True)
    paths = []
    for name, url, start, end, total, checksum in REGIONS:
        path = data_dir / name
        if not path.is_file() or digest(path) != checksum:
            fetch_blocks(url, path, start, end, total, checksum)
        paths.append(path)
    return paths[0], paths[1]
