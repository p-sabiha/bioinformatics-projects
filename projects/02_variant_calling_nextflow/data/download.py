"""Materialise a checksum-pinned human chr22 experiment for Nextflow."""

import gzip
from pathlib import Path
import sys
import shutil

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from portfolio import fetch  # noqa: E402

BASE = (
    "https://raw.githubusercontent.com/nf-core/test-datasets/"
    "8fd482fd268da2a95ba826eb5e714c8660331182/data/genomics/homo_sapiens/"
)
FILES = {
    "NA12878.bam": (
        BASE + "illumina/bam/NA12878.chr22.bam",
        "b426496fe3622f7633247d52a08ccda2638ab47cc0bb8dbbc818d80810a26154",
    ),
    "truth.vcf.gz": (
        BASE + "illumina/vcf/NA12878_GIAB.chr22.vcf.gz",
        "223eab360b192e1e6e0e202a0310d6cbeb9a70bf0c1e7729653ce88d30e8a4bc",
    ),
    "hg38.gtf.gz": (
        BASE + "riboseq_expression/price/Homo_sapiens.GRCh38.111_chr19_22.pc.gtf.gz",
        "7532bd886ae97fe0f3266067d1ca3e18a0bed97ad0590220a5a513de4096aa80",
    ),
    "chr22.seq": (
        "https://www.ebi.ac.uk/ena/cram/md5/ac37ec46683600f808cdd41eac1d55cd",
        "274ab72138cb75f47b96084319e995b66eceb7e966b7196bf90b460f4c20c009",
    ),
}


def download():
    for name, (url, checksum) in FILES.items():
        fetch(url, HERE / name, checksum)

    # ENA returns the unwrapped chromosome with the exact M5 in the BAM header.
    sequence = (HERE / "chr22.seq").read_bytes()
    if len(sequence) != 50_818_468 or not sequence.isalpha():
        raise ValueError("Expected the GRCh38 chromosome 22 sequence")
    with (HERE / "reference.fa").open("wb") as out:
        out.write(b">chr22\n")
        for start in range(0, len(sequence), 80):
            out.write(sequence[start : start + 80] + b"\n")

    with gzip.open(HERE / "hg38.gtf.gz", "rt") as gtf, (HERE / "chr22.gtf").open("w") as out:
        for line in gtf:
            if line.startswith("22\t"):
                out.write("chr" + line)


if __name__ == "__main__":
    download()
    if "--stage" in sys.argv:
        for filename in ("NA12878.bam", "truth.vcf.gz", "reference.fa", "chr22.gtf"):
            shutil.copyfile(HERE / filename, filename)
