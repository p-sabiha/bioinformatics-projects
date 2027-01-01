# Reading BRCA1 evidence one allele at a time

At position 43,045,685 on chromosome 17, ClinVar lists both T→A and T→C. Only one has a matching gnomAD exome record in this release. If you join the two databases on position alone, you give the second allele evidence that belongs to the first. This project shows how to catch that error and what a correct match can tell you.

## What the databases measure

DNA stores instructions for proteins. A change to one DNA letter can change an amino acid in the resulting protein. Geneticists call that a **missense** change. Its effect depends on the transcript and on how the altered protein works. [BRCA1](https://www.ncbi.nlm.nih.gov/gene/672) helps cells repair DNA damage. A [missense change](https://www.genome.gov/genetics-glossary/Missense-Mutation) can also leave protein function intact.

[ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/intro/) collects submitted interpretations. The germline classification field summarises what submitters have reported about a variant. The [review status](https://www.ncbi.nlm.nih.gov/clinvar/docs/review_status/) describes the evidence review behind that summary. A single submission with criteria, disagreement between submitters and an expert panel assessment carry different meanings. A variant record can also span several conditions.

gnomAD measures how often an allele occurs among sampled chromosomes. An allele observed frequently enough may be difficult to reconcile with a rare, highly penetrant disease mechanism. Penetrance describes how often people carrying a variant develop the associated trait. Neither database estimates any particular person’s risk here. This exercise uses public, aggregate records only.

## Trace a join

Run `python run.py` from this folder. [run.py](run.py) starts by calling [data/download.py](data/download.py). The two files use the same GRCh38 reference assembly. Their tabix indexes identify compressed blocks covering BRCA1, so the downloader can request those byte ranges without fetching a whole chromosome. It checks the server’s response range and each file’s SHA-256 digest. The block edges can include fragments of neighbouring records.

Follow three functions in [src/evidence.py](src/evidence.py).

1. `records()` reads the tab-separated variant call format (VCF) columns. It limits positions to 43,044,292–43,170,245 and keeps a single reference base and a single alternate base. It removes the `chr` prefix to make the chromosome names agree. The join key is `(chromosome, position, REF, ALT)`. Removing a prefix cannot convert between genome assemblies.
2. `clinical()` requires BRCA1 as the only annotated gene, a missense consequence and a germline classification. A consequence listed for one transcript may differ on another. The genomic HGVS string describes the sequence change on a specified reference accession.
3. `annotate()` looks up each ClinVar key in gnomAD. It retains unmatched ClinVar rows, just like a left join. An inner join would hide 2,816 unmatched alleles. Repeated keys raise an error so one row cannot silently overwrite another.

Try the same code on the [reduced test files](tests/fixtures/). These contain selected rows from the pinned releases with unrelated INFO fields removed. No network access is needed.

```python
from pathlib import Path
from src.evidence import annotate

folder = Path("tests/fixtures")
small = annotate(folder / "clinvar.tsv.gz", folder / "gnomad.tsv.gz")
pair = small.loc[small.pos == 43045685]
print(pair[["alt", "variation_id", "gnomad_filter", "af", "evidence"]])
```

For T→A, the file reports seven alternate copies among 1,461,434 called alleles. Dividing gives an observed frequency of about 0.00000479. For T→C the frequency stays missing. A third variant, 43,045,683 A→C, passes quality filters and has one observed copy, yet its maximum filtering frequency is unavailable. These are three different outcomes.

## Which frequency should you read?

The observed frequency `AF` equals alternate allele count divided by the number of called alleles `AN`. The denominator changes with coverage. The suffix `_sas` refers to the South Asian genetic ancestry group in this release. The pooled value can conceal a higher frequency in one group.

At 43,045,698 T→G, the overall frequency is `54 / 1461448`, about 0.000037. The South Asian frequency is `52 / 86144`, about 0.000604. gnomAD’s [filtering allele frequency](https://gnomad.broadinstitute.org/news/2018-10-gnomad-v2-1) accounts for sampling uncertainty. We read the maximum of the group-specific 95% filtering frequencies from `fafmax_faf95_max`. Here the maximum is 0.00047235 and the reported group is `sas`. Using the pooled frequency would put this record in a different band.

`frequency_band()` first distinguishes no match, failed quality filters and missing FAF95. Only passing records with a reported maximum enter the numeric comparison. The exercise uses the boundaries in [Table 1 of the 2024 ClinGen ENIGMA paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11393667/).

| Maximum FAF95 as a fraction | Worksheet flag |
|---|---|
| At least 0.001 | BA1 range |
| At least 0.0001 and below 0.001 | BS1 strong range |
| At least 0.00002 and below 0.0001 | BS1 supporting range |
| Below 0.00002 | Below BS1 |

BA1 and BS1 describe benign evidence criteria in the published framework. **These flags test only numerical thresholds.** The project uses gnomAD v4.1 exomes and omits the full review of population subsets, founder effects, read depth and other evidence required for clinical use. The frequency table keeps the labels as submitted. The [separate coding panel](LEARN.md) applies additional teaching rules. Missing data cannot establish the rarity criterion PM2.

## Read the outputs

[The full table](results/tables/evidence.csv) retains 4,242 alleles. In [src/figures.py](src/figures.py), the first chart follows the count down to 698 alleles with passing records and reported maxima. The heatmap and chromosome plot use this smaller denominator. An empty stretch on the plot could reflect where exomes have coverage or which alleles ClinVar contains.

The [frequency review table](results/tables/frequency_review.csv) contains 210 alleles in the three flagged bands. [src/report.py](src/report.py) selects examples for [REPORT.md](REPORT.md). Find ClinVar ID 37659. Its BA1-range value coexists with conflicting submitted classifications in the archive. The report keeps both observations visible for review. The live ClinVar page can differ from this snapshot.

## Interview questions

**Why use four fields instead of a position?** Different alternate bases at the same position can have different frequencies and consequences.

**What does a blank AF mean?** Check the match and quality fields first. A missing record supplies no measured denominator. A measured zero with positive AN is a different observation.

**Why retain the submitted label and the frequency flag separately?** They answer different questions. Resolving disagreement requires condition-specific submissions and additional evidence.

**Does a value below BS1 support pathogenicity?** No. It only falls below this screen’s numeric cutoffs.

## Five exercises

1. Replace the four-field key with position alone in a scratch copy. Expect a duplicate at 43,045,685. Restore the full key and rerun the tests.
2. Compare `len(small)` with `small.pos.nunique()`. Expect seven distinct alleles at six positions. Explain why both counts are correct.
3. Inspect 43,045,691 T→G. Its FAF95 exceeds 0.0001, but the filter is `AS_VQSR`. Expect “Failed QC” to take precedence.
4. In a scratch copy of `frequency_band()`, change each inclusive comparison to a strict one. Run `python -m pytest tests`. Expect the published-boundary test to fail. Restore all three comparisons.
5. Count rows in the review table where `group == "sas"`. Expect 39. This counts alleles whose maximum FAF95 came from that group. It cannot estimate population disease prevalence.
