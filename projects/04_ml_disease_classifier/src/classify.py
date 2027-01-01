"""Fold-specific preprocessing, validation and two views of the fitted L1 model."""

from typing import NamedTuple

import numpy as np
import pandas as pd
from sklearn.dummy import DummyClassifier
from sklearn.ensemble import GradientBoostingClassifier, RandomForestClassifier
from sklearn.feature_selection import VarianceThreshold, SelectKBest, f_classif
from sklearn.impute import SimpleImputer
from sklearn.inspection import permutation_importance
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, average_precision_score, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

SEED = 42


def models():
    estimators = {
        "L1": LogisticRegression(penalty="l1", solver="liblinear", C=0.3, random_state=SEED),
        "Forest": RandomForestClassifier(
            n_estimators=180, min_samples_leaf=3, random_state=SEED, n_jobs=2
        ),
        "Boost": GradientBoostingClassifier(
            n_estimators=75, max_depth=2, learning_rate=0.05, random_state=SEED
        ),
    }
    result = {"Majority": DummyClassifier(strategy="most_frequent")}
    for name, model in estimators.items():
        result[name] = make_pipeline(
            SimpleImputer(strategy="median"),
            VarianceThreshold(),
            StandardScaler(),
            SelectKBest(f_classif, k=100),
            model,
        )
    return result


def metrics(y, probabilities):
    return dict(
        auc=roc_auc_score(y, probabilities),
        ap=average_precision_score(y, probabilities),
        accuracy=accuracy_score(y, probabilities >= 0.5),
    )


def split(X, y, meta):
    if not X.index.equals(y.index) or not X.index.is_unique or not X.columns.is_unique:
        raise ValueError("Ambiguous sample or feature")
    meta = meta.loc[X.index]
    if (
        not meta.subject_id.is_unique
        or not meta["learning set"].isin(["TRAINING", "VALIDATION", "TEST"]).all()
    ):
        raise ValueError("Duplicate subject or unexpected partition")
    final = meta["learning set"].eq("TEST")
    return X.loc[~final], X.loc[final], y.loc[~final], y.loc[final]


def explain(pipe, X, y):
    features = pipe[:-1].get_feature_names_out()
    result = permutation_importance(
        pipe[-1],
        pipe[:-1].transform(X),
        y,
        scoring="neg_brier_score",
        random_state=SEED,
        n_repeats=12,
    )
    return pd.Series(result.importances_mean, index=features)


class LinearShap(NamedTuple):
    base_log_odds: float
    values: pd.DataFrame
    expression: pd.DataFrame


def linear_shap(pipe, background, observations):
    """Exact interventional SHAP for the fitted binary logit, without test labels."""
    if not background.index.intersection(observations.index).empty:
        raise ValueError("The SHAP background overlaps held-out participants")
    transform, model = pipe[:-1], pipe[-1]
    if not np.array_equal(model.classes_, [0, 1]):
        raise ValueError("Expected control and Parkinson labels 0 and 1")
    # Use the fitted screen and scaler unchanged, including for the training mean.
    mean = transform.transform(background).mean(axis=0)
    z = transform.transform(observations)
    coef = model.coef_[0]
    base = float(model.intercept_[0] + mean @ coef)
    expression = pd.DataFrame(
        z, index=observations.index, columns=transform.get_feature_names_out()
    )
    values = (expression - mean) * coef
    if not np.allclose(base + values.sum(axis=1), model.decision_function(z), atol=1e-10, rtol=0):
        raise ValueError("SHAP contributions do not reconstruct the fitted log odds")
    return LinearShap(base, values, expression)


def evaluate(X, y, meta):
    train, test, labels, truth = split(X, y, meta)
    cv = StratifiedGroupKFold(5, shuffle=True, random_state=SEED)
    records = []
    effects = []
    for fold, (a, b) in enumerate(cv.split(train, labels, meta.loc[train.index, "batch"]), 1):
        for name, estimator in models().items():
            estimator.fit(train.iloc[a], labels.iloc[a])
            probs = estimator.predict_proba(train.iloc[b])[:, 1]
            records.append(dict(fold=fold, model=name, **metrics(labels.iloc[b], probs)))
            if name == "L1":
                effects.append(explain(estimator, train.iloc[b], labels.iloc[b]))
    # A feature absent from the fold's fitted model cannot change its predictions.
    effects = pd.concat(effects, axis=1)
    changes = effects.fillna(0)
    top = pd.DataFrame(
        {
            "mean": changes.mean(axis=1),
            "sd": changes.std(axis=1),
            "folds_selected": effects.count(axis=1),
        }
    ).nlargest(20, "mean")
    predictions = truth.rename("actual").to_frame()
    final = {}
    for name, estimator in models().items():
        estimator.fit(train, labels)
        predictions[name] = estimator.predict_proba(test)[:, 1]
        final[name] = metrics(truth, predictions[name])
        if name == "L1":
            attribution = linear_shap(estimator, train, test)
    return (
        predictions,
        pd.DataFrame(final).T,
        pd.DataFrame(records),
        top.rename_axis("gene").reset_index(),
        attribution,
    )
