# What can you infer from a VCF?

Open the [two rare calls](results/tables/rare.csv). The first alternate allele appears 12 times among 118,880 called chromosomes. The second appears 105 times among 152,322. Both sit in a region with a similar copy elsewhere in the genome. A short read can match either copy. Before trying to explain a disease mechanism, ask whether the sequence change has been located reliably.

**This is an exercise in evaluating evidence. No clinical decisions should be made from the output.**

## From a read to an allele

A read samples part of a DNA molecule. Project 02 aligns reads to a reference and records differences as variants. A VCF record gives the chromosome, a one-based position, the reference sequence (REF) and one or more alternatives (ALT). A deletion often includes a shared base to anchor it. Project 02 splits alternatives and left-aligns indels. As a result, 97 coordinates produce 99 alleles.

A transcript is an RNA copy of part of a gene. Different transcripts can use different exons. SnpEff predicts how a sequence change relates to each transcript. A missense change replaces an amino acid. A stop gain introduces a premature termination signal. Consequences describe sequence changes. Whether the change explains disease depends on the gene, transcript, inheritance pattern and evidence from people or experiments.

## Follow one execution

Run `python run.py` in this directory. Read [run.py](run.py) alongside the files it creates.

1. [data/download.py](data/download.py) checks the byte ranges and hashes of compressed database blocks. [src/chr22.py](src/chr22.py) gives the chromosome 22 offsets. A tabix index maps genome coordinates to compressed blocks. Reading just the relevant blocks saves downloading entire chromosomes.
2. [src/sample.py](src/sample.py) reads the first SnpEff ANN record from the full VCF or its compact export. This matches project 02’s summary. It loses other transcript interpretations. A clinical review would choose an appropriate transcript and inspect the rest.
3. `matches()` compares the GRCh38 chromosome, position, REF and ALT. At 16,584,662 the sample has C→A and gnomAD has CA→C. A position-only join could transfer a deletion’s frequency to a substitution. A missing hit may also reflect different indel representation or low coverage.
4. [src/criteria.py](src/criteria.py) keeps the rare filter separate from the evidence rules. Only passing records with positive global AF below 0.001 appear in the rare file. Both rare calls remain uncertain. Low complexity or segmental duplication blocks scoring for 94 passing records. One more record failed gnomAD QC and one lacked an exact match.
5. [src/panel.py](src/panel.py) reads a separate set of 1,791 public chromosome 17 alleles with VEP annotations. It selects a single [MANE](https://www.ncbi.nlm.nih.gov/refseq/MANE/) transcript pair so the same protein position has the same meaning. This panel includes gene overlaps and requires a gnomAD match. The [broader frequency exercise](FREQUENCY.md) starts with all 4,242 eligible single-gene ClinVar missense alleles and retains missing matches.
6. [src/summary.py](src/summary.py) writes three sample plots and a [standalone report](results/clinical_report.html). [src/evidence.py](src/evidence.py), [src/figures.py](src/figures.py) and [src/report.py](src/report.py) build the supplementary [BRCA1 frequency review](BRCA1.md).

## Read the rules as assumptions

[ACMG/AMP](https://pmc.ncbi.nlm.nih.gov/articles/PMC4544753/) defines evidence categories. The code below adopts a few numerical checks so that you can audit each result. The cutoffs and guard conditions do not constitute a complete expert specification. The clinical significance submitted for the allele under study never sets its score.

| Code | Question | What this exercise checks |
|---|---|---|
| PVS1, +8 | Could the variant remove protein function in a gene where this matters? | BRCA1 MANE stop gain, LOFTEE high confidence, no filters or flags and a passing 50-base rule. |
| PS1, +4 | Does a different nucleotide change give the same established pathogenic amino acid substitution? | Same BRCA1 transcript and protein change, different DNA change and ClinVar ID, expert-panel pathogenic comparator. Both records must pass gnomAD QC and have SpliceAI maximum ≤0.1. |
| PM2, +1 | Is there adequate evidence of absence? | Require explicit zero AC and AF with AN ≥100,000. This denominator is a teaching safeguard. Variant-only files make this hard to establish. |
| PP3, +1 | Does a computational model predict a damaging missense change? | [REVEL ≥0.644](https://pmc.ncbi.nlm.nih.gov/articles/PMC9748256/) counts once at supporting strength. Skip it when PS1 applies. |
| BA1, −8 | Is the allele very common for the proposed rare-disease setting? | On chromosome 22, screen for [AF above 5% with ≥2,000 alleles](https://www.clinicalgenome.org/site/assets/files/5756/variant_classification_using_acmg_amp_interpreting_sequence_guidelines_harrison.pdf) in any of afr, amr, eas, nfe or sas. In BRCA1 use maximum FAF95 ≥0.001. |
| BS1, −4 or −1 | Does frequency exceed a disease-specific threshold below BA1? | For BRCA1 only, use [ENIGMA filtering frequencies](https://pmc.ncbi.nlm.nih.gov/articles/PMC11393667/) ≥0.0001 for strong or ≥0.00002 for supporting. Assign at most one population code. |

AC counts alternate copies and AN counts all called alleles. AF is AC divided by AN. FAF95 is a filtering frequency that accounts for sampling uncertainty. Pooled AF can hide a higher frequency in one ancestry group. These rules omit founder exceptions, disease-specific calibration of predictors, alternative transcripts, segregation and functional review.

A premature stop can trigger RNA degradation through nonsense-mediated decay. Stops near the final exon junction or in the last exon can escape it. Compare ClinVar 55546 with 55601. Both have high-confidence loss-of-function annotations. Only 55546 passes this positional check. The [PVS1 recommendations](https://pubmed.ncbi.nlm.nih.gov/30192042/) require further transcript and mechanism review. The differing outcome for 55601 illustrates how a simplified rule can miss established evidence.

The [point system](https://pmc.ncbi.nlm.nih.gov/articles/PMC8011844/) makes the contribution of each rule explicit. We keep −1 uncertain, following a [conservative modification](https://pmc.ncbi.nlm.nih.gov/articles/PMC9771967/). Totals ≥10 are pathogenic, 6–9 likely pathogenic, −1 to 5 uncertain (VUS), −6 to −2 likely benign and ≤−7 benign. Any opposing signs force VUS. Inspect `status` to distinguish withheld evidence from a scored result. The strongest compatible combination here sums to nine. Reaching ten would require additional independent evidence beyond this implementation. No allele qualified for PS1 or PM2.

## Interview questions

**Why avoid copying a ClinVar label?** A submission can be specific to a condition, transcript or mode of inheritance. Check the [review status](https://www.ncbi.nlm.nih.gov/clinvar/docs/review_status/) and underlying evidence. Using the target label as both an input and a benchmark would make the comparison circular.

**Why use explicit rules instead of training a classifier?** These small, preselected data have no independent diagnostic ground truth. An auditable rule shows exactly which information is missing.

**Why would a lab use two reviewers?** One person assembles the variant, transcript and primary evidence. A second checks the identity, coverage, disease mechanism, independence of evidence and wording before release. They reconcile disagreements and document the rationale. Exact sign-off procedures depend on the laboratory. This script supplies neither review.

**Does an empty findings list rule out disease?** No. It covers a short chromosome 22 interval, with limited annotations and evidence. Even an unscored allele can have an important effect.

## Five exercises

1. In a scratch copy, log all database records at chromosome 22 position 16,584,662 before filtering ALT. Expect CA→C in the genome reference and no exact C→A hit.
2. Change `RARE_AF` to 0.0005. Expect only 16,584,661 G→A in the rare table. Its duplication flag still blocks scoring. Restore the cutoff.
3. Plot the counts of `status` in [sample.csv](results/tables/sample.csv). Expect 94 difficult regions, three screened, one failed and one unmatched.
4. Inspect the [panel](results/tables/brca1_panel.csv) for p.Asn1647Lys. Expect two DNA changes with low splice scores. Neither provides an expert-panel pathogenic comparator. Explain why the other allele cannot receive PS1.
5. In a scratch copy, remove the 50-base check and run `python -m pytest tests/test_panel.py`. Expect the terminal-stop example to fail. Restore the check and run all tests.
