# BRCA1 · Germline variant evidence review

**Educational database review. No patient, clinical specimen or diagnostic conclusion.**

## Scope and method

GRCh38 chromosome 17, positions 43,044,292–43,170,245. The query retains biallelic SNVs with BRCA1 as the only listed gene, a missense consequence and a germline classification field in the ClinVar 2025-12-21 archive. Consequences may vary by transcript. The comparison uses gnomAD v4.1 exomes and exact chromosome, position, reference and alternate alleles.

## Findings

Of 4,242 records, 1,379 matched a passing site. 210 reached a published BRCA1 frequency threshold. 3 records in the BA1 range have conflicting submissions. 2 flagged records have expert-panel pathogenic classifications.

The table shows the first benign and conflicting BA1 examples by coordinate, followed by all flagged expert-panel pathogenic records.

| ClinVar ID | Genomic HGVS | Archived germline label | Maximum FAF95 | Group | Frequency flag |
|---|---|---|---:|---|---|
| [41830](https://www.ncbi.nlm.nih.gov/clinvar/variation/41830/) | NC_000017.11:g.43070958C>T | Benign | 0.0350313 | sas | BA1 range |
| [37659](https://www.ncbi.nlm.nih.gov/clinvar/variation/37659/) | NC_000017.11:g.43049179A>G | Conflicting classifications of pathogenicity | 0.00121671 | afr | BA1 range |
| [17694](https://www.ncbi.nlm.nih.gov/clinvar/variation/17694/) | NC_000017.11:g.43051071A>C | Pathogenic | 3.983e-05 | afr | BS1 supporting range |
| [37636](https://www.ncbi.nlm.nih.gov/clinvar/variation/37636/) | NC_000017.11:g.43063930C>T | Pathogenic | 2.005e-05 | eas | BS1 supporting range |

## Interpretation and limitations

The expert-panel examples illustrate why a population screen cannot replace a full review. Preserve the submitted label. Review the current condition-specific submissions and inspect coverage, ancestry, potential founder effects, the relevant transcript, segregation and functional evidence before applying criteria.

The screen applies only the numeric ranges in the [ClinGen ENIGMA recommendations](https://pmc.ncbi.nlm.nih.gov/articles/PMC11393667/). It does not assess read-depth requirements or other evidence needed to assign the codes clinically. Missing alleles and missing maxima do not receive PM2. A value below the cutoff provides no pathogenicity inference.

[All records](results/tables/evidence.csv) · [Frequency review queue](results/tables/frequency_review.csv) · [Methods](README.md)
