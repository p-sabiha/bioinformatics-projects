"""Audit a local checkout without downloading data or importing scientific packages.

    python tools/check_portfolio.py
    python tools/check_portfolio.py 01_rnaseq_deg_pipeline --working-tree

The default file list comes from the Git index. File contents and sizes always
come from disk. Run on a clean checkout to check exactly what a reader receives.
"""

import argparse
import re
import struct
import subprocess
from pathlib import Path
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[1]
PROJECTS = [
    Path("projects/01_rnaseq_deg_pipeline"),
    Path("projects/02_variant_calling_nextflow"),
    Path("projects/03_clinical_variant_interpretation"),
    Path("projects/04_ml_disease_classifier"),
    Path("projects/05_virtual_screening"),
    Path("projects/06_scrnaseq_analysis"),
]


def inventory(include_new):
    args = ["git", "ls-files", "-z", "--cached"]
    if include_new:
        args.extend(["--others", "--exclude-standard"])
    names = subprocess.check_output(args, cwd=ROOT).decode().split("\0")
    return {Path(name) for name in names if name}


def dpi_ok(path):
    """PNG pHYs stores horizontal and vertical pixels per metre with unit code 1."""
    with path.open("rb") as png:
        if png.read(8) != b"\x89PNG\r\n\x1a\n":
            return False
        while len(header := png.read(8)) == 8:
            length, kind = struct.unpack(">I4s", header)
            if kind == b"pHYs" and length == 9:
                payload = png.read(9)
                if len(payload) == 9:
                    x, y, unit = struct.unpack(">IIB", payload)
                    return unit == 1 and all(round(n * 0.0254) == 150 for n in (x, y))
                return False
            png.seek(length + 4, 1)  # Payload and checksum.
    return False


def local_links(document):
    """Read inline Markdown links and HTML src/href attributes, excluding URL fragments."""
    text = (ROOT / document).read_text()
    text = re.sub(r"```.*?```", "", text, flags=re.S)
    links = re.findall(r"(!?)\[[^\]]*\]\(\s*<?([^\s>)]+)", text)
    for attribute, url in re.findall(r"""(src|href)=["']([^"']+)["']""", text):
        links.append((attribute == "src", url))
    for image, url in links:
        parsed = urlsplit(url)
        if not parsed.path or parsed.scheme or parsed.netloc:
            continue
        path = (ROOT / document.parent / unquote(parsed.path)).resolve()
        yield bool(image), path.relative_to(ROOT) if path.is_relative_to(ROOT) else path


def check_project(project, files, issues):
    members = {path.relative_to(project) for path in files if path.is_relative_to(project)}
    for required in ("README.md", "LEARN.md", "run.py", "data/.gitignore"):
        if Path(required) not in members:
            issues.append(f"{project} needs {required}")
    if not members.intersection({Path("data/download.py"), Path("data/download.sh")}):
        issues.append(f"{project} needs data/download.py or data/download.sh")
    for pattern in ("src/*.py", "tests/test_*.py", "tests/fixtures/*", "results/tables/*.csv"):
        if not any(p.match(pattern) for p in members):
            issues.append(f"{project} has no {pattern}")
    figures = {project / p for p in members if p.match("results/figures/*.png")}
    if len(figures) < 3:
        issues.append(f"{project} has fewer than three figures")
    readme = project / "README.md"
    embedded = {p for image, p in local_links(readme) if image} if readme in files else set()
    for figure in sorted(figures):
        if figure not in embedded:
            issues.append(f"{figure} missing from README")
        if not dpi_ok(ROOT / figure):
            issues.append(f"{figure} missing 150 dpi metadata")
    for path in sorted(members):
        if path.parts[0] == "data" and str(path) not in {
            "data/.gitignore",
            "data/download.py",
            "data/download.sh",
            "data/__init__.py",
        }:
            issues.append(f"Check for a raw download in {project / path}")
        elif (
            path == Path("results/tables/teaching_sites.vcf")
            and project.name == "02_variant_calling_nextflow"
        ):
            text = (ROOT / project / path).read_text()
            rows = [line.split("\t") for line in text.splitlines() if not line.startswith("#")]
            if (
                not rows
                or "##INFO=<ID=ANN," not in text
                or any(
                    len(row) != 8
                    or (row[2], row[5], row[6]) != (".", ".", ".")
                    or not row[7].startswith("ANN=")
                    or ";" in row[7]
                    or row[7].count("|") != 15
                    for row in rows
                )
            ):
                issues.append(f"Unexpected Nextflow teaching export in {project / path}")
        elif (
            path == Path("results/tables/annotated.vcf")
            and project.name == "03_clinical_variant_interpretation"
        ):
            text = (ROOT / project / path).read_text()
            if "##INFO=<ID=FREQ_BAND," not in text or any(
                len(line.split("\t")) != 8 for line in text.splitlines() if not line.startswith("#")
            ):
                issues.append(f"Unexpected clinical variant output in {project / path}")
        elif path.parts[:2] != ("tests", "fixtures") and path.suffix.lower() in {
            ".fastq",
            ".fq",
            ".bam",
            ".sam",
            ".vcf",
            ".gtf",
            ".fasta",
            ".fa",
            ".gmt",
            ".h5ad",
            ".gz",
            ".bz2",
            ".zip",
            ".tar",
            ".parquet",
        }:
            issues.append(f"Possible raw or intermediate file in {project / path}")
        if path.parts[0] == "results" and (ROOT / project / path).stat().st_size >= 5_000_000:
            issues.append(f"{project / path} reaches 5 MB")
    print(f"{project}: {len(figures)} figures, {len(members)} files")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("projects", nargs="*", help="project names or paths, default all six")
    parser.add_argument("--working-tree", action="store_true", help="include new nonignored files")
    args = parser.parse_args()
    selected = {Path(name).name for name in args.projects}
    unknown = selected - {p.name for p in PROJECTS}
    if unknown:
        parser.error(f"unknown projects: {sorted(unknown)}")

    files = inventory(args.working_tree)
    issues = []
    missing = {p for p in files if not (ROOT / p).is_file()}
    issues.extend(f"{p} absent from disk" for p in sorted(missing))
    files -= missing
    size = sum((ROOT / path).stat().st_size for path in files)
    if size >= 200_000_000:
        issues.append("Checkout reaches 200 MB")
    documents = (
        set() if selected else {Path("README.md"), Path("COURSEWORK.md"), Path("env/README.md")}
    )
    for project in PROJECTS:
        if not selected or project.name in selected:
            check_project(project, files, issues)
            documents.update(p for p in files if p.is_relative_to(project) and p.suffix == ".md")
    targets = files | {folder for p in files for folder in p.parents}
    for doc in sorted(documents):
        if doc not in files:
            issues.append(f"Missing {doc}")
            continue
        for _, target in local_links(doc):
            if target not in targets:
                issues.append(f"{doc} links to missing {target}")
    print(f"Checkout: {size / 1_000_000:.2f} MB. Issues: {len(issues)}.")
    for issue in issues:
        print(f"- {issue}")
    return int(bool(issues))


if __name__ == "__main__":
    raise SystemExit(main())
