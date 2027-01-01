from data.download import download, DATA, fetch_blocks
from portfolio import style
from src.chr22 import download_regions
from src.criteria import classify
from src.evidence import annotate
from src.panel import panel
from src.sample import annotate_sample
from src.summary import summarize
from src.report import report, write_vcf
from src.figures import draw


def main():
    style()
    folder = DATA.parent / "results"
    tables = folder / "tables"
    tables.mkdir(exist_ok=True, parents=True)
    study = DATA.parents[1] / "02_variant_calling_nextflow" / "results"
    vcf = study / "runtime" / "annotated.vcf"
    if not vcf.is_file():
        vcf = study / "tables" / "teaching_sites.vcf"
    print(f"Reading {vcf.name} from project 02")
    sample = classify(annotate_sample(vcf, *download_regions(DATA, fetch_blocks)))
    sample.to_csv(tables / "sample.csv", index=False)
    sample.loc[sample.rare].to_csv(tables / "rare.csv", index=False)

    # Keep the independent BRCA1 references separate from the chromosome 22 sample.
    exomes = download()
    reference = classify(panel(*exomes))
    reference.to_csv(tables / "brca1_panel.csv", index=False)
    summarize(sample, reference, folder)
    print(sample.tier.value_counts())

    frame = annotate(*exomes)
    flagged = frame.loc[frame.evidence.str.startswith(("BA1", "BS1"))]
    frame.to_csv(tables / "evidence.csv", index=False)
    flagged.to_csv(tables / "frequency_review.csv", index=False)
    write_vcf(frame, tables / "annotated.vcf")
    report(frame, flagged, DATA.parent / "REPORT.md")
    draw(frame, folder / "figures")
    print(frame.evidence.value_counts())


if __name__ == "__main__":
    main()
