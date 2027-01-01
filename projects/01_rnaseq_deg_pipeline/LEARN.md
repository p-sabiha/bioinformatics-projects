# Reading a paired RNA-seq experiment

A colon tumour and the surrounding tissue share a patient. Comparing them gives us a way to ask which genes change consistently with the tissue type while allowing people to differ in their starting expression levels.

Cells transcribe DNA into RNA. In bulk RNA sequencing, a library contains fragments from many cells in the same tissue. Reads assigned to a gene give an estimate of how much of its RNA was present. There are at least three reasons for a higher count in a tumour sample. Individual cells could transcribe more of the gene, the tissue could contain more cells of a type that expresses it, or the sequencer could have read more fragments from that library. Normalisation addresses the last possibility. Distinguishing the first two requires more evidence.

## Follow one sample through the code

Start with [run.py](run.py). Read each function call in `main()` alongside its output under `results/`. Run `python run.py` from this folder after installing the repository dependencies.

1. [data/download.py](data/download.py) retrieves the GEO series metadata and the expression table for GSE104836. The [shared downloader](../../portfolio.py) checks file contents against a SHA-256 digest before using a cached copy. The project also retrieves two gene-set libraries, which list the genes associated with each biological term.
2. [src/inputs.py](src/inputs.py) reads the tissue and pair labels. The first sample title in the metadata is `29C`. The first count column in the expression file is `X101C_COUNT`. Joining these files by position would quietly assign the wrong patient. The parser strips the prefix and suffix, checks sample membership, and puts the count rows in metadata order. A cross-tabulation verifies that every donor contributes one sample of each tissue.
3. The expression file also contains TPM values and gene annotations. The parser selects only the count columns and transposes them so rows represent samples and columns represent genes. It excludes 28 date-like labels, including two occurrences of `1-Mar`. These resemble spreadsheet conversions of gene symbols. Guessing a replacement could merge distinct genes.
4. [src/differential.py](src/differential.py) checks for invalid counts and duplicated identifiers. Its `quality()` function sums the counts for each sample and computes the fraction of genes with a positive count. These values go into [samples.csv](results/tables/samples.csv). Compare library size and detection together. Low values for both warrant closer inspection before excluding a sample.

To verify the join yourself, open Python in this folder after the download and run the following.

```python
from data.download import download
from src.inputs import read_geo

counts, meta = read_geo(*download())
print(counts.shape)
print(meta.loc[["29C", "29N"]])
print(counts.loc[["29C", "29N"], "A1BG"])
```

You should see 20 samples by 37,336 genes. Donor 29 has 169 counts for A1BG in the tumour and 87 in the matched tissue. The totals for the two libraries are 55,912,121 and 46,906,012. The raw ratio of 169 to 87 describes just one pair with unequal sequencing depth. The next step estimates an effect across all ten pairs.

## How the comparison works

`fit()` keeps genes with at least 10 counts in at least 10 samples, the size of the smaller group here. This leaves 23,760 genes. A gene detected only in the ten tumours can still pass. Demanding expression in every sample could remove just such a signal.

[PyDESeq2](https://doi.org/10.1093/bioinformatics/btad547) estimates a size factor for each library using ratios across genes. This limits the influence of a few extremely abundant transcripts. It relies on having enough genes whose relative levels are stable across samples. TPM already adjusts for gene length and library composition, losing the original count scale required by this model.

The [DESeq2 model](https://doi.org/10.1186/s13059-014-0550-8) allows the variance of a count to exceed its mean. For a negative binomial distribution, the variance is **μ + αμ²**, where μ is the expected count and α represents dispersion. A Poisson model forces α to zero. With biological variability that can produce overly confident tests. PyDESeq2 shares information across genes to stabilise dispersion estimates in a small study.

Read `~ donor + condition` as a separate starting level for each person plus a common shift for cancer on the log scale. Each gene gets its own fit. The Wald statistic divides the estimated shift by its standard error. Positive values point towards cancer because `fit()` receives cancer as the numerator of the contrast.

Open [differential.csv](results/tables/differential.csv) and trace a row from `baseMean` through `log2FoldChange`, `lfcSE`, `stat`, `pvalue` and `padj`. Independent filtering uses average expression to set aside weakly informative tests before Benjamini–Hochberg correction. A missing adjusted value cannot qualify as a discovery. The [hit list](results/tables/hits.csv) requires both `padj < 0.05` and an absolute log₂ fold change of at least 1. That magnitude corresponds to doubling or halving. The Wald test itself tests a zero shift.

Try the first row, KIAA1199. Dividing 3.5738 by 0.2058 gives a Wald statistic of about 17.37. To interpret the magnitude, compute `2 ** 3.5738`. The fitted expression ratio is about 11.9, with higher expression in the tumour samples.

## Read the figures in order

[src/figures.py](src/figures.py) gives four views of the experiment.

- **Sample quality.** After the library checks, the variance-stabilising transformation (VST) reduces the dependence of variability on abundance. PCA finds directions of large variation in those transformed profiles. The correlation heatmap compares pairs of samples. Check whether any apparent separation also follows library size. Raw integer counts remain the input to the statistical test.
- **Individual genes.** A volcano plot places effect size on the horizontal axis and evidence against a zero shift on the vertical axis. The MA plot shows whether large effects concentrate among low-count genes. The top-20 heatmap centres and scales each gene across samples. A warm cell means high expression relative to that gene's own average. The selection already used tissue labels, so separation in this heatmap gives no independent validation.
- **Paired counts.** Follow `paired_values()` through [paired_counts.csv](results/tables/paired_counts.csv). Each value is the observed count divided by that sample’s size factor. The [paired plot](results/figures/paired_counts.png) connects a donor’s two tissues on a log₂(count + 1) scale. Find donor 29 and check that the zero for MMP7 remains visible. The added one is a plotting choice and never enters the fitted model.
- **Gene sets.** [src/enrichment.py](src/enrichment.py) asks two different questions. In [enrichment.csv](results/tables/enrichment.csv), GO biological processes and KEGG pathways are tested for excess overlap with the hit list. Expected overlap equals set size times the fraction of eligible genes called hits. Fold enrichment divides observed by expected overlap. The background includes genes with an adjusted p-value. Each library gets a separate multiple-testing correction, including terms with zero hits. The dot plot displays leading terms, so check their FDR values before interpreting them.

For the extracellular matrix organisation term, 162 genes were eligible. The expected overlap is `162 * 4037 / 23760 = 27.525`. Observing 72 hits gives `72 / 27.525 ≈ 2.62` times the expected number. This describes the frequency of hits, so it does not imply a 2.62-fold increase in RNA abundance.

The overlap test pools both directions. For a directional question, [gsea.csv](results/tables/gsea.csv) uses the entire finite Wald ranking. GSEA walks down the list, increasing a running score at pathway members and decreasing it elsewhere. A positive normalised enrichment score indicates concentration towards the cancer end. The 1,000 gene-set permutations assess how unusual that concentration is for sets of comparable size. They leave the patient pairs intact. A displayed permutation p-value of zero means the run found no equally extreme result in its finite null sample. It cannot establish zero probability. Both analyses consider sets with 15–500 measured members.

## Interview questions

**How many independent patients were studied?** Ten. Counting both tissues as separate people would ignore within-person dependence.

**Why avoid a t-test on raw counts?** The spread changes with the mean and depth varies across libraries. The fitted count model handles both and incorporates matching.

**Does a 5% false discovery rate mean my favourite gene has a 95% chance of being real?** No. The target concerns the expected fraction of false discoveries among rejected hypotheses over repeated studies. The additional fold-change screen is a descriptive selection step.

**Can expression prove that a pathway is active in tumour cells?** Tissue composition and regulation after transcription complicate that inference. Cell-specific measurements or an independent functional assay would help distinguish explanations.

## Five exercises

1. Reverse the rows of `meta` immediately before `fit()`. Expect a misalignment error. Restore order with `meta.loc[counts.index]` and confirm the check passes.
2. Swap the case and control arguments in `fit()`. Expect reversed signs for the log fold changes and Wald statistics, with essentially unchanged two-sided p-values. Restore the contrast before interpreting figures.
3. Compare the paired model with `~ condition` alone. Expect different estimates of uncertainty because patient-level differences now enter the residual variation. Count changes in both directions. There is no guarantee every gene loses precision.
4. Raise the absolute effect cutoff to 2 in `hits()` and update the volcano colours and guide lines to match. Expect a subset of the original hits, unchanged gene-level tests and a potentially different overlap ranking. The full GSEA ranking should stay fixed.
5. Plot the VST values for the first gene in `hits.csv` against condition and connect the two points for each donor. Expect ten lines. Count the pairs whose direction agrees with the fitted effect and look for a single unusually steep line.
