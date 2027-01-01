# Reproducing the portfolio

## Python

Use Python 3.11. The paths below start at the repository root. A virtual environment keeps the scientific libraries separate from system packages.

```bash
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -r env/requirements.txt
python -m pip check
python -m ruff check portfolio.py projects tools
python -m pytest -q
python tools/check_portfolio.py
```

The last command checks local links, image resolution, embedded figures, output sizes and input-file exclusions using the Git index. It needs a Git checkout. The other commands work from a ZIP as well.

The small offline test excerpts come from the public sources named in each study. The tests check parsing and numerical logic. A full run also tests the source servers, native tools and figure generation.

## External tools on Linux or WSL2

For the sequencing workflow or docking, first install the tools from [environment.yml](environment.yml) with conda or micromamba. Start in a fresh shell at the repository root, or run `deactivate` to leave an active Python venv first. Activate the tools before the Python environment. This leaves tools such as Vina on the search path and keeps PyMOL's own Python separate.

```bash
conda env create -f env/environment.yml
conda activate portfolio-tools
source .venv/bin/activate
vina --version
obabel -V
nextflow -version
```

Run each study from its folder. Begin with `python run.py`. To test the sequencing workflow without downloading reads, see its [workflow guide](../projects/02_variant_calling_nextflow/README.md).

## Docking on Apple Silicon

The local reference run used the [official AutoDock Vina 1.2.7 release](https://github.com/forlilab/AutoDock-Vina/releases/tag/v1.2.7). Put its `vina_1.2.7_mac_aarch64` executable on the search path under the name `vina`. Start in a fresh shell at the repository root to set up Open Babel and PyMOL.

```bash
conda create -n structure -c conda-forge python=3.11 openbabel=3.2.1 pymol-open-source=3.1.0
conda activate structure
source .venv/bin/activate
cd projects/05_virtual_screening
python run.py
```

## Checking a rerun

1. Run the study in a separate clone. Give CPU-heavy searches and first-time compilation time to finish.
2. Check the input identifiers, sample totals and control tables against the README. A checksum failure can indicate a new source release. Investigate the change before accepting a new digest.
3. Use `git diff --stat` and compare the CSVs. Floating-point libraries, font rendering, graph layouts and search binaries can affect exact bytes on different systems.
4. Inspect your changes before staging. Full inputs and intermediates stay under ignored paths. Keep generated Python environments and caches outside the upload.

## Integration checks

The [push and pull request checks](../.github/workflows/ci.yml) run Ruff, offline tests and the repository audit. A separate [manual Linux integration workflow](../.github/workflows/nextflow-docker.yml) runs Nextflow with Docker from a fresh checkout and passes the full VCF to project 03. It compares read counts, GIAB overlaps and the two sample tables against the committed outputs. This check needs access to the public data archives and BioContainers registry.
