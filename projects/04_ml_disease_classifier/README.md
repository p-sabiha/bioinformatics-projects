Can whole-blood expression distinguish idiopathic Parkinson’s disease from healthy controls in new participants?

![ROC curves with a majority baseline](results/figures/roc.png)

**Gradient boosting reached 0.717 test ROC AUC (95% interval 0.591–0.831) versus 0.500 for the majority baseline.** Its mean AUC across held-out batches was lower at 0.602 versus 0.500. The 70-person test set is too small to rank these models confidently.

| Model | Mean validation AUC | Test AUC (95% CI) | Average precision | Accuracy |
|---|---:|---:|---:|---:|
| Majority | .500 | .500 (.500–.500) | .429 | .571 |
| L1 logistic | .626 | .695 (.567–.810) | .662 | .586 |
| Random forest | .641 | .690 (.563–.808) | .620 | .557 |
| Gradient boosting | .602 | .717 (.591–.831) | .657 | .643 |

### Data and method

[GENEPARK GSE99039](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE99nnn/GSE99039/matrix/GSE99039_series_matrix.txt.gz) (63,827,685 bytes) · [GPL570 annotation](https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz) (8,471,521 bytes) · [KEGG 2021](https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=KEGG_2021_Human) (209,631 bytes).

- Retain 205 cases and 233 controls. Average unambiguous probes per gene within each sample.
- Reserve the published TEST set. Split the other 368 participants into five stratified, batch-disjoint folds.
- Inside training folds, impute medians, remove constant genes, scale and select 100 genes by ANOVA.
- Fit three fixed classifiers and a majority predictor. Use 0.5 for classification.
- Permute each selected L1 input 12 times on validation samples. Average Brier loss increases across folds.
- Refit on development participants and evaluate all models once per run on 30 cases and 40 controls.
- Estimate [95% percentile intervals](results/tables/auc_intervals.csv) from 10,000 within-class resamples of those participants. These assume independent participants and hold models fixed. Shared batch effects could make the intervals too narrow.

Run `python run.py` here after [installation](../../env/requirements.txt). [Study guide](LEARN.md) · [Fold scores](results/tables/folds.csv)

### What the genes suggest

PTGDS leads the primary [validation permutation analysis](results/tables/importance.csv). All 20 error bars (mean ± one fold SD) cross zero.

Separately, [interventional SHAP](results/tables/shap_summary.csv) explains the final L1 model’s [70 test predictions](results/tables/shap_values.csv) relative to the training mean. TPGS1 has the largest mean absolute contribution (0.427 log odds).

Neither top 20 overlaps the KEGG Parkinson disease set. [KIR2DL1](https://www.ncbi.nlm.nih.gov/gene/3802) and [CSF3R](https://www.ncbi.nlm.nih.gov/gene/1441) point to immune cells. Blood composition could explain some signal.

The deposited arrays already underwent cohort-level normalization. Twelve of 13 test batches also occur in development. Independent laboratory validation remains open.

![Precision and recall](results/figures/pr.png)
![Classification errors](results/figures/confusion.png)
![Permutation effects](results/figures/importance.png)
![SHAP contributions for the 20 leading genes, one dot per test participant](results/figures/shap_summary.png)
