"""Write a public-variant worksheet without inferring an individual's risk."""

from pathlib import Path
import pandas as pd


def report(frame, flagged, output: Path):
    expert = flagged.loc[
        flagged.review.eq("reviewed_by_expert_panel") & flagged.clinvar.eq("Pathogenic")
    ]
    conflicting = flagged.loc[
        flagged.evidence.eq("BA1 range") & flagged.clinvar.str.startswith("Conflicting")
    ]
    benign = flagged.loc[flagged.evidence.eq("BA1 range") & flagged.clinvar.eq("Benign")]
    examples = pd.concat([benign.head(1), conflicting.head(1), expert])
    lines = [
        "# BRCA1 · Germline variant evidence review",
        "",
        "**Educational database review. No patient, clinical specimen or diagnostic conclusion.**",
        "",
        "## Scope and method",
        "",
        "GRCh38 chromosome 17, positions 43,044,292–43,170,245. The query retains biallelic SNVs "
        "with BRCA1 as the only listed gene, a missense consequence and a germline classification field "
        "in the ClinVar 2025-12-21 archive. Consequences may vary by transcript. The comparison uses "
        "gnomAD v4.1 exomes and exact chromosome, position, reference and alternate alleles.",
        "",
        "## Findings",
        "",
        f"Of {len(frame):,} records, {frame.gnomad_filter.eq('PASS').sum():,} matched a passing site. "
        f"{len(flagged):,} reached a published BRCA1 frequency threshold. "
        f"{len(conflicting)} records in the BA1 range have conflicting submissions. "
        f"{len(expert)} flagged records have expert-panel pathogenic classifications.",
        "",
        "The table shows the first benign and conflicting BA1 examples by coordinate, followed by all flagged expert-panel pathogenic records.",
        "",
        "| ClinVar ID | Genomic HGVS | Archived germline label | Maximum FAF95 | Group | Frequency flag |",
        "|---|---|---|---:|---|---|",
    ]
    for row in examples.itertuples():
        label = row.clinvar.replace("_", " ")
        url = f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{row.variation_id}/"
        lines.append(
            f"| [{row.variation_id}]({url}) | {row.hgvs} | {label} | {row.max_faf95:.6g} | {row.group} | {row.evidence} |"
        )
    lines.extend(
        [
            "",
            "## Interpretation and limitations",
            "",
            "The expert-panel examples illustrate why a population screen cannot replace a full review. "
            "Preserve the submitted label. Review the current condition-specific submissions and inspect "
            "coverage, ancestry, potential founder effects, the relevant transcript, segregation and functional evidence before applying criteria.",
            "",
            "The screen applies only the numeric ranges in the [ClinGen ENIGMA recommendations](https://pmc.ncbi.nlm.nih.gov/articles/PMC11393667/). "
            "It does not assess read-depth requirements or other evidence needed to assign the codes clinically. "
            "Missing alleles and missing maxima do not receive PM2. A value below the cutoff provides no pathogenicity inference.",
            "",
            "[All records](results/tables/evidence.csv) · [Frequency review queue](results/tables/frequency_review.csv) · [Methods](README.md)",
        ]
    )
    output.write_text("\n".join(lines) + "\n")


def write_vcf(frame, path):
    """Emit a derived sites-only VCF. No patient genotypes or raw INFO payloads."""
    fields = [
        ("CV_CLASS", "String", "Archived ClinVar aggregate germline classification", "clinvar"),
        ("CV_REVIEW", "String", "ClinVar review status", "review"),
        ("GN_FILTER", "String", "gnomAD exome filter status", "gnomad_filter"),
        ("GN_AF", "Float", "Global gnomAD exome allele frequency", "af"),
        ("GN_FAF95", "Float", "Maximum gnomAD group filtering allele frequency", "max_faf95"),
        ("FREQ_BAND", "String", "Educational frequency screen only", "evidence"),
    ]
    with path.open("w") as out:
        out.write("##fileformat=VCFv4.2\n##reference=GRCh38\n##contig=<ID=17>\n")
        for name, kind, description, _ in fields:
            out.write(f'##INFO=<ID={name},Number=1,Type={kind},Description="{description}">\n')
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for row in frame.itertuples():
            info = []
            for name, _, _, column in fields:
                v = getattr(row, column)
                if pd.notna(v):
                    text = str(v).replace(",", "%2C").replace(";", "%3B").replace(" ", "_")
                    info.append(f"{name}={text}")
            out.write(
                f"{row.chrom}\t{row.pos}\t{row.variation_id}\t{row.ref}\t{row.alt}\t.\t.\t{';'.join(info)}\n"
            )
