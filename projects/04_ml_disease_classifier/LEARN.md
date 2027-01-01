# Can blood RNA distinguish people with Parkinson’s disease from healthy controls?

A blood sample contains several kinds of cells. Each cell transcribes some genes more actively than others. An expression microarray uses short DNA probes to detect the resulting transcripts. After processing, a higher intensity generally means more of that RNA in the sample. If a gene appears more abundant in one group, the cells might be making more RNA, or the sample might contain more cells that express that gene.

The [GENEPARK study](https://pubmed.ncbi.nlm.nih.gov/28916538/) asked whether whole blood carries a signal of idiopathic Parkinson’s disease (IPD). “Idiopathic” means the cause is unknown. Here, the positive class is IPD and the negative class is healthy controls. The study also contains people with other diagnoses. Excluding them limits the question we can answer. A model that separates cases from healthy controls could still struggle to distinguish similar neurological conditions.

## Trace one measurement

Run `python run.py` from this folder. Follow [run.py](run.py) into [data/download.py](data/download.py). The [shared downloader](../../portfolio.py) checks the GEO files against their expected hashes. The series matrix gives expression and sample details. The platform file links probe sets to genes.

In [src/cohort.py](src/cohort.py), `metadata()` reads each sample’s named fields. The order of those fields varies, so taking the same row number for every sample can silently mislabel people. `gene_map()` drops missing and ambiguous mappings. For example, probe set `1007_s_at` maps to both MIR4640 and DDR1. Assigning it to each gene would duplicate evidence.

For sample `GSM2630758`, two probe sets map uniquely to RFC2. Their values are 5.199 and 4.336. The mean, 4.7675, becomes a single feature. Each average uses one person’s data and a fixed annotation, so it can be computed before splitting. The trade-off is that probe sets detecting different transcripts can disagree.

Try this in Python from the project folder.

```python
import pandas as pd
from data.download import download
from src.cohort import load, metadata

paths = download()
X, y = load(*paths)
meta = metadata(paths[0])
print(X.shape, X.loc["GSM2630758", "RFC2"], y.loc["GSM2630758"])
print(pd.crosstab(meta["learning set"], meta["disease label"]))
```

Expect 438 rows and 20,848 gene columns in `X`, and label 0 for this sample. The transpose in `load()` puts each person on one row, as scikit-learn expects.

## What was held out?

In [src/classify.py](src/classify.py), `split()` reserves the study’s TEST group of 40 controls and 30 cases. TRAINING and VALIDATION together provide 368 people for model development. Subject IDs must be unique. We retain the published partition but fit our own models.

Samples processed together can share technical artefacts. A random split can let a model recognise a processing batch that happens to contain many cases. Within development, `StratifiedGroupKFold` holds out whole batches, trying to preserve class proportions. Batches differ in size, so folds can differ in both size and case fraction. Verify this with the same split as `evaluate()`.

```python
from sklearn.model_selection import StratifiedGroupKFold
from src.classify import SEED, split

train, test, labels, truth = split(X, y, meta)
groups = meta.loc[train.index, "batch"]
cv = StratifiedGroupKFold(5, shuffle=True, random_state=SEED)
for a, b in cv.split(train, labels, groups):
    assert set(groups.iloc[a]).isdisjoint(groups.iloc[b])
    print(len(a), len(b), groups.iloc[b].nunique(), labels.iloc[b].sum())
```

The first fold fits on 263 people and evaluates 105 people from eight batches. Each person contributes to exactly one validation fold. The final test addresses a different question. Its people are new, but 12 of its 13 batches also occur in development.

There is another limit. The deposited matrix already underwent robust multi-array average (RMA) processing, log transformation and quantile normalisation. Quantile normalisation aligns intensity distributions using a shared reference across arrays. The deposited values cannot establish that the reference excluded test arrays. A prospective study could start from raw files, estimate a reference on training arrays and freeze it for incoming samples.

## Follow a fold through the pipeline

In `models()`, scikit-learn chains the following steps. Every call to `fit()` learns from that fold’s training rows alone.

1. Fill missing values using each gene’s training median. Drop genes with zero variance.
2. Centre each remaining gene and divide by its training standard deviation. This makes the penalty on regression coefficients comparable across genes.
3. Rank genes by how much their group means differ relative to variation within groups. `SelectKBest` keeps 100. Ranking on the full cohort would let validation labels help decide which genes the model sees.
4. Fit the classifier. L1 logistic regression adds a penalty proportional to the sum of absolute coefficients, pushing some to zero. Random forests average many trees fitted to resampled data. Gradient boosting fits shallow trees in sequence to correct earlier errors. Trees can capture interactions, though screening one gene at a time may discard useful combinations.

The majority classifier ignores expression and predicts the most common training label. Compare each fold with its own baseline in [folds.csv](results/tables/folds.csv). The settings are fixed. To tune them and estimate validation performance fairly, add an inner grouped split inside each training fold.

## Read the results

[src/plots.py](src/plots.py) displays the probabilities saved in [predictions.csv](results/tables/predictions.csv) after refitting on all development rows. Compare every model with Majority in [test.csv](results/tables/test.csv).

- **ROC area** measures how often a case ranks above a control, awarding half credit for ties. A constant predictor ties every pair.
- **Average precision** summarises precision as more cases are retrieved. The constant predictor’s reference is the case fraction in the evaluated group. A different prevalence changes that benchmark.
- **Confusion matrices** apply a threshold of 0.5. Check the lower-left cell for missed cases and the upper-right for false alarms. A majority predictor can get many controls right while missing every case.

Read the forest panel by row. It finds 14 of the 30 cases and correctly labels 25 of the 40 controls. Majority finds zero cases and gets all 40 controls right. The forest therefore gets one fewer person right overall, even though it ranks cases above controls more often than the baseline. Which errors matter most depends on the intended use.

[src/uncertainty.py](src/uncertainty.py) asks how much the test AUC might vary with the people sampled. Each of 10,000 draws takes 30 cases and 40 controls with replacement. One participant can appear several times, always carrying their original predictions for all four models. In each draw, compare every case score with every control score. Divide wins plus half the ties by 1,200 pairs. The 2.5th and 97.5th percentiles give the [95% interval](results/tables/auc_intervals.csv). The majority baseline ties every pair, so both limits equal 0.5.

The intervals assume independent participants within each class. Shared processing batches may make them too narrow. They omit variation from retraining the models or changing laboratories. To compare two classifiers directly, calculate their AUC difference inside each shared draw. Overlap between their individual intervals cannot settle that comparison.

Recompute the intervals directly from the saved predictions without fitting any models.

```python
import pandas as pd
from src.uncertainty import auc_intervals

predictions = pd.read_csv("results/tables/predictions.csv", index_col="GSM")
print(auc_intervals(predictions))
```

## Which genes help predict validation outcomes?

For the primary [permutation analysis](results/tables/importance.csv), `explain()` shuffles one selected gene among validation samples 12 times. Brier loss is the mean squared difference between a predicted probability and a zero-or-one outcome. Scikit-learn scores **negative** loss, so a drop in that score is an increase in error. A positive effect means the L1 model relied on the original ordering.

A gene absent from a fold’s 100 features contributes zero in that fold. `folds_selected` counts passes through the feature screen, even if L1 later set the coefficient to zero. The bars show fold-to-fold standard deviation. Correlated genes can substitute for each other, and a gene with a large average effect can depend on a single fold.

Compare PTGDS, which passed the screen in every fold, with CSF3R, which passed just once. After ranking the genes, `run.py` checks their symbols against the KEGG Parkinson disease pathway using `parkinson_genes()`. None of the top 20 matches. That narrow check gives little support for interpreting these blood features as a direct readout of that pathway. It cannot rule out a broader association.

## Why did the final model give one person this score?

The [SHAP summary](results/figures/shap_summary.png) answers a separate question. After fitting the final L1 model, `linear_shap()` explains each test prediction using the 368 development participants as its background. It uses no test labels. No feature selection or tuning follows this step.

Logistic regression adds weighted expression values to an intercept to predict **log odds**, or `log(p / (1 - p))` for model probability `p`. Start with the mean development log odds. To replace a gene’s background mean with a person’s expression, add its fitted coefficient times the difference. The change is the same in any order because this model has no interaction terms.

That gives the exact [interventional SHAP formula](https://shap.readthedocs.io/en/latest/generated/shap.LinearExplainer.html) for each selected gene. Both expression and its development mean use the fitted scaler. The [official logistic regression example](https://shap.readthedocs.io/en/latest/example_notebooks/tabular_examples/linear_models/Sentiment%20Analysis%20with%20Logistic%20Regression.html) explains why the contributions add on the log-odds scale. Convert to probability only after adding them.

Try reconstructing all 70 probabilities from [shap_values.csv](results/tables/shap_values.csv).

```python
import numpy as np
import pandas as pd

values = pd.read_csv("results/tables/shap_values.csv", index_col="GSM")
base = values.pop("base_log_odds")
log_odds = base + values.sum(axis=1)
probability = 1 / (1 + np.exp(-log_odds))
saved = pd.read_csv("results/tables/predictions.csv", index_col="GSM")
assert probability.index.equals(saved.index)
np.testing.assert_allclose(probability, saved["L1"], atol=1e-9, rtol=0)
print(base.iloc[0], values.iloc[0]["TPGS1"], log_odds.iloc[0], probability.iloc[0])
```

For `GSM2631220`, TPGS1 contributes −0.207. The 100 contributions together add +0.237 to the starting −0.058, giving +0.179 log odds and a model probability of 0.545. A single gene can pull in the opposite direction from the final prediction.

Each dot is one participant. Red indicates higher expression relative to training, blue lower. The [ranking](results/tables/shap_summary.csv) uses mean absolute contribution. TPGS1 leads, while PTGDS leads the validation permutation ranking. A large contribution can move a prediction in the wrong direction. Neither top 20 overlaps the KEGG pathway. Interventional SHAP ignores dependencies among genes, so correlated genes can receive very different credit. These values describe the fitted model and cannot establish biological causes.

## Interview questions

**Why can screening leak information even if the final model never sees test labels?** A screen using those labels can select chance associations that already suit the test set.

**Why group by batch when all subjects are unique?** Different people can share processing artefacts. Grouping tests whether the model carries over to another batch.

**Can a useful ranking still miss most cases?** Yes. Scores can order cases above controls while staying below the chosen decision threshold.

**Does a large permutation effect establish a Parkinson’s mechanism?** No. It measures predictive reliance in this cohort. Blood cell proportions, treatment and sample handling could contribute to the association.

## Five exercises

Keep TEST closed during experiments. Use the development rows and the grouped loop above.

1. Reverse `y` with `y.iloc[::-1]` before calling `split()`. Expect a sample alignment error. Restore the order with `y.reindex(X.index)`.
2. Plot case fraction by validation fold. Expect unequal heights because whole batches must move together. Draw the development case fraction as a reference.
3. Reduce `k` from 100 to 25. Expect 25 columns entering each classifier and a changed importance ranking. Compare validation scores with the majority baseline before drawing conclusions.
4. Change L1 to L2 in the logistic model and count nonzero coefficients. Expect a denser model because L2 penalises squared coefficient size and rarely sets weights exactly to zero.
5. Lower the validation threshold from 0.5 to 0.3. The number of predicted cases can only increase or stay fixed. ROC area and average precision should be unchanged because the underlying probabilities stayed the same.
