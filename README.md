# Sabiha Patan · Medical bioinformatics

M.Sc. Medical Bioinformatics student at SRIHER, Chennai, working on human genomics and reproducible pipelines. Seeking full-time bioinformatics, computational biology or data science roles in India from mid-2027.

[![CI](https://github.com/p-sabiha/bioinformatics-projects/actions/workflows/ci.yml/badge.svg)](https://github.com/p-sabiha/bioinformatics-projects/actions/workflows/ci.yml)  [LinkedIn](https://linkedin.com/in/sabiha-patan) · [Email](mailto:ps.patansabiha@gmail.com) · [Setup](env/README.md)

| [Paired colon RNA-seq](projects/01_rnaseq_deg_pipeline/) | [Single-cell atlas](projects/06_scrnaseq_analysis/) | [CDK2 redocking](projects/05_virtual_screening/) |
|:---:|:---:|:---:|
| ![Volcano plot](projects/01_rnaseq_deg_pipeline/results/figures/volcano.png) | ![PBMC cell types](projects/06_scrnaseq_analysis/results/figures/cell_types.png) | ![SU9516 poses](projects/05_virtual_screening/results/figures/overlay.png) |

## Six showcase projects

| Study | Result | Key tools | Walkthrough |
|---|---|---|---|
| [01 · Paired RNA-seq](projects/01_rnaseq_deg_pipeline/) | 4,037 genes met both significance and fold-change thresholds across 10 colon tissue pairs. | PyDESeq2, GSEApy | [Guide](projects/01_rnaseq_deg_pipeline/LEARN.md) |
| [02 · Variant calling](projects/02_variant_calling_nextflow/) | 99 calls passed filtering, matching 82 of 83 GIAB reference alleles. | Nextflow DSL2, BWA, bcftools, MultiQC | [Guide](projects/02_variant_calling_nextflow/LEARN.md) |
| [03 · Variant interpretation](projects/03_clinical_variant_interpretation/) | Both rare calls fell in duplicated sequence. The [teaching report](projects/03_clinical_variant_interpretation/results/clinical_report.html) explains why neither passed review. | SnpEff, ClinVar, gnomAD | [Guide](projects/03_clinical_variant_interpretation/LEARN.md) |
| [04 · Parkinson’s classifier](projects/04_ml_disease_classifier/) | Gradient boosting reached 0.717 test ROC AUC against a 0.500 majority baseline. | scikit-learn, grouped validation, SHAP | [Guide](projects/04_ml_disease_classifier/LEARN.md) |
| [05 · CDK2 virtual screening](projects/05_virtual_screening/) | Redocked the bound ligand within 1.26 Å and ranked 235 compounds. | RDKit, Vina, PyMOL | [Guide](projects/05_virtual_screening/LEARN.md) |
| [06 · Single-cell RNA-seq](projects/06_scrnaseq_analysis/) | Nine communities emerged from 2,621 quality-filtered blood cell profiles. | Scanpy, Leiden, UMAP | [Guide](projects/06_scrnaseq_analysis/LEARN.md) |

These six educational studies build on the first three semesters of the M.Sc. and were developed with AI assistance. All use public data. The results are for learning only.

## Publication

Patan Sabiha, co-author. [Investigating Alternative Splicing Events in Amyotrophic lateral Sclerosis with RNA-Sequence Analysis and Deep Learning](https://doi.org/10.53365/nrfhh.3585). *Natural Resources for Human Health*, 2026.

## Semester 4 dissertation · In progress

The 18-credit dissertation at Sri Ramachandra Institute of Higher Education and Research will be documented here once results are available.

## Coursework

These are learning exercises from the M.Sc. curriculum, built on small sample datasets.

[Semester 1 · 4 R and C exercises](semester-1/) · [Semester 2 · 10 Python exercises](semester-2/) · [120 practice problems](semester-2/python-practice/) · [Coursework index](COURSEWORK.md)

## Planned

- QSAR regression on ChEMBL
- Splice-site CNN connected to the ALS publication
- Protein interaction network analysis
- DuckDB versus pandas benchmark

## Run locally

Use Python 3.11. From the repository root on macOS or Linux, run the following.

```bash
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -r env/requirements.txt
python -m pytest -q
cd projects/01_rnaseq_deg_pipeline
python run.py
```

To explore the saved results for all six studies, run this from the repository root with the Python environment active.

```bash
python -m streamlit run tools/explore.py --server.address 127.0.0.1 --browser.gatherUsageStats false
```

The [viewer](tools/explore.py) reads local tables. Try changing the volcano cutoffs, selecting a blood cell population or sorting docking scores by molecular flexibility.

Run `python run.py` from each study folder. First runs need internet access. Downloaded files stay under ignored directories.

Use **Linux x86-64 or WSL2** for the pinned [Nextflow and docking environments](env/README.md). Project 02 includes Docker and Conda profiles. Project 05 also documents the Apple Silicon setup. Project 03 includes a processed VCF so it runs independently of the sequencing toolchain.
