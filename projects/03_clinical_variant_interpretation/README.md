Which chromosome 22 calls from NA12878 remain worth reviewing after checking population frequency and sequence quality?

![First SnpEff consequence per alternate allele](results/figures/consequences.png)

**99 calls, 98 gnomAD matches, no exact ClinVar matches.** Two of 97 passing matches had global frequency below 0.1%. Both fell in segmental duplications. Three alleles met the benign frequency rule. The other 96 stayed uncertain because evidence was withheld. No sample allele reached a pathogenic or likely pathogenic tier.

**Teaching implementation only. This is not a validated diagnostic tool.** [Download the standalone HTML report](results/clinical_report.html) · [All decisions](results/tables/sample.csv) · [Rare alleles](results/tables/rare.csv)

## Reproduce

Install the [Python requirements](../../env/requirements.txt) and run `python run.py` here. It reads project 02’s `results/runtime/annotated.vcf` if present. A clean checkout uses its [processed SnpEff export](../02_variant_calling_nextflow/results/tables/teaching_sites.vcf) (17,354 bytes).

## Method

- Read the first SnpEff consequence per split allele from [project 02](../02_variant_calling_nextflow/).
- Match GRCh38 chromosome, position, REF and ALT to both archives.
- Retain the submitted classification and review status independently of the teaching tier.
- Filter positive global AF below 0.001 in passing records. Withhold evidence for missing, failed, low-complexity or duplicated sites.
- Evaluate six limited [ACMG/AMP](https://pmc.ncbi.nlm.nih.gov/articles/PMC4544753/) rules. **BA1** screens common alleles, **BS1** checks BRCA1 filtering frequency, **PM2** requires measured absence and **PP3** checks a missense prediction. **PVS1** and **PS1** screen BRCA1 stop gains and equivalent protein changes.
- Map points to five tiers and hold opposing codes for review. [See thresholds, assumptions and exercises](LEARN.md).

All other criteria are omitted, including segregation, de novo, phenotype and functional evidence. A small interval in a public benchmark cannot exclude disease. Uncertain here includes alleles that could not be scored.

![Log-frequency distribution with rare threshold](results/figures/frequency.png)
![Five tiers including zero-count classes](results/figures/tiers.png)

## Verified GRCh38 data

The ClinVar header records 2025-12-21. The downloader checks inclusive byte ranges and SHA-256 digests. These indexed blocks cover chromosome 22 for the sample and chromosome 17 for the independent exercise.

| Archive | File bytes | Compressed bytes requested | Index bytes |
|---|---:|---|---:|
| [ClinVar 2025-12-21](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/archive_2.0/2025/clinvar_20251221.vcf.gz) | 181,881,189 | 170336354–170341844 and 146057516–146924312 | [605,576](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/archive_2.0/2025/clinvar_20251221.vcf.gz.tbi) |
| [gnomAD v4.1 genomes, chr22](https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/genomes/gnomad.genomes.v4.1.sites.chr22.vcf.bgz) | 8,731,339,280 | 1043311111–1057305692 | [36,654](https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/genomes/gnomad.genomes.v4.1.sites.chr22.vcf.bgz.tbi) |
| [gnomAD v4.1 exomes, chr17](https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/exomes/gnomad.exomes.v4.1.sites.chr17.vcf.bgz) | 12,017,042,594 | 6175437716–6210642439 | [55,983](https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/exomes/gnomad.exomes.v4.1.sites.chr17.vcf.bgz.tbi) |

## Separate BRCA1 exercise

The [VEP panel](results/tables/brca1_panel.csv) contains 1,791 matched missense and stop-gain alleles from public archives. **These are independent of NA12878.** The HTML appendix lists 90 likely pathogenic teaching examples. Thirty-seven rows have opposing codes. None qualify for PS1 or PM2.

<details>
<summary>Inspect the broader BRCA1 frequency review</summary>

The [missense-only analysis](BRCA1.md) follows all 4,242 eligible ClinVar alleles, including unmatched records. Of 698 evaluable alleles, 210 met a frequency threshold. [Inspect the exceptions](REPORT.md).

![BRCA1 evidence availability](results/figures/review.png)
![Clinical submissions by frequency band](results/figures/labels.png)
![Maximum filtering frequency by position](results/figures/positions.png)

</details>
