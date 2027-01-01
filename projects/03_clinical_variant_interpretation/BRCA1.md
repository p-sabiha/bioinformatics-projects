How often does population frequency warrant a closer look at a BRCA1 missense allele in ClinVar?

![BRCA1 variants retained at each step](results/figures/review.png)

**210 of 4,242 alleles reached a frequency threshold.** Only 698 had a passing gnomAD record with a reported maximum filtering allele frequency. Two flagged alleles had expert-panel pathogenic classifications, illustrating the risk of relying on a single criterion. [Read the evidence report](REPORT.md).

### Verified public inputs

| GRCh38 VCF | Total bytes | Downloaded range, inclusive | Bytes read |
|---|---:|---|---:|
| [ClinVar 2025-12-21](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/archive_2.0/2025/clinvar_20251221.vcf.gz) | 181,881,189 | 146057516–146924312 | 866,797 |
| [gnomAD v4.1 exomes, chromosome 17](https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/exomes/gnomad.exomes.v4.1.sites.chr17.vcf.bgz) | 12,017,042,594 | 6175437716–6210642439 | 35,204,724 |

The [ClinVar index](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/archive_2.0/2025/clinvar_20251221.vcf.gz.tbi) (605,576 bytes) and [gnomAD index](https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/exomes/gnomad.exomes.v4.1.sites.chr17.vcf.bgz.tbi) (55,983 bytes) identified the blocks. Each run reuses verified offsets and checksums.

### Method

- Select biallelic single-base substitutions in the [BRCA1 interval](https://rest.ensembl.org/lookup/symbol/homo_sapiens/BRCA1?content-type=application/json).
- Require a missense consequence and BRCA1 as the only annotated gene.
- Match chromosome, position and both alleles. Retain [ClinVar germline review status](https://www.ncbi.nlm.nih.gov/clinvar/docs/review_status/) separately.
- Keep unmatched, failed-QC and missing-frequency records distinct.
- Compare passing maximum FAF95 values to [ClinGen ENIGMA](https://pmc.ncbi.nlm.nih.gov/articles/PMC11393667/) frequency bands for BRCA1. The lower bounds are 0.001 for BA1, 0.0001 for BS1 strong and 0.00002 for BS1 supporting.
- Export [annotated sites](results/tables/annotated.vcf), [all evidence](results/tables/evidence.csv) and a [review queue](results/tables/frequency_review.csv).

### Run and limitations

Install the [Python requirements](../../env/requirements.txt), then run `python run.py` here. [Guided exercises](FREQUENCY.md)

This educational screen uses only population evidence. Full ACMG/AMP classification requires additional review. It cannot diagnose patients, resolve conflicting submissions or infer pathogenicity from rarity.

![Submitted labels by evidence band](results/figures/labels.png)
![Position and filtering frequency](results/figures/positions.png)
