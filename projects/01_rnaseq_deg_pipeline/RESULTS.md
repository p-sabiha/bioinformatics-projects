# A matrix-remodeling signal in paired colon tissue

The [sample sheet](results/tables/samples.csv) links each tumor to non-tumor tissue from the same donor. In the [gene table](results/tables/differential.csv), 9,103 genes met the adjusted P threshold. Adding a twofold effect threshold retained 4,037.

Two of the six strongest associations point to different parts of matrix turnover. [MMP7](https://www.ncbi.nlm.nih.gov/gene/4316) encodes a protease involved in extracellular matrix breakdown and had a tumor log₂ fold change of +6.71. [COL11A1](https://www.ncbi.nlm.nih.gov/gene/01301) encodes a collagen chain and increased by +5.53 on the same scale. Increased transcripts for both degradation and structure are consistent with active remodeling. Neither measurement directly assays protein activity.

## Do the individual pairs agree?

In all ten [donor pairs](results/tables/paired_counts.csv), tumor tissue had higher size-factor-normalized counts for MMP7 and COL11A1 and lower counts for [SFRP1](https://www.ncbi.nlm.nih.gov/gene/6422/), a regulator of Wnt signaling. SFRP1 had the smallest adjusted P among genes with lower tumor expression (log₂ fold change −4.02). RNA levels alone cannot establish Wnt pathway activity.

![Normalized counts connected by donor for MMP7, COL11A1 and SFRP1](results/figures/paired_counts.png)

The direction was consistent, but tumor MMP7 counts ranged from about 33 in donor 29 to 2,755 in donor 57 after normalization. The plot adds one before taking log₂ so the zero in donor 29's non-tumor sample remains visible. These three genes were chosen after inspecting the same cohort's results. The plot describes variation within this cohort and provides no independent validation.

## Pathways and limits

The [GO overlap test](results/tables/enrichment.csv) counted 72 of 162 measured genes in extracellular matrix organization, against about 28 expected from the overall selection rate (adjusted P 6.41 × 10⁻¹³). The test combines both directions. In the [ranked analysis](results/tables/gsea.csv), base excision repair leaned toward cancer (NES +2.29), while bile secretion leaned toward non-tumor tissue (NES −2.26). Reported zeros in permutation columns reflect finite sampling. Ties affect about 0.73% of the ranked list.

Stromal abundance could explain part of the signal. A useful follow-up would compare the same genes separately within epithelial and stromal cells in an independent colon cohort. The heatmap reuses the genes selected here and cannot validate a classifier.
