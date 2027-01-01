"""Fixture is the first twelve rows of the saved GENEPARK test predictions."""

from importlib import import_module
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from sklearn.metrics import roc_auc_score

auc_intervals = import_module("projects.04_ml_disease_classifier.src.uncertainty").auc_intervals
DATA = Path(__file__).parent / "fixtures" / "predictions.csv"


def test_intervals_use_the_same_stratified_participant_draws_for_all_models():
    predictions = pd.read_csv(DATA, index_col="GSM")
    result = auc_intervals(predictions, draws=40, seed=11)
    assert list(result.index) == ["Majority", "L1", "Forest", "Boost"]
    assert (result.loc["Majority", ["auc", "lower_95", "upper_95"]] == 0.5).all()

    # Independently score the same resampled rows using scikit-learn.
    rng = np.random.default_rng(11)
    groups = [predictions.index[predictions.actual == label] for label in (1, 0)]
    samples = [rng.choice(group, (40, len(group))) for group in groups]
    rows = np.concatenate(samples, axis=1)
    for name in result.index:
        expected = [
            roc_auc_score(predictions.loc[ids, "actual"], predictions.loc[ids, name])
            for ids in rows
        ]
        bounds = result.loc[name, ["lower_95", "upper_95"]]
        np.testing.assert_allclose(bounds, np.quantile(expected, [0.025, 0.975]))
    pd.testing.assert_frame_equal(result, auc_intervals(predictions, draws=40, seed=11))


def test_undefined_auc_and_repeated_participants_are_rejected():
    predictions = pd.read_csv(DATA, index_col="GSM")
    with pytest.raises(ValueError, match="both case and control"):
        auc_intervals(predictions[predictions.actual == 1])
    with pytest.raises(ValueError, match="distinct participants"):
        auc_intervals(pd.concat([predictions, predictions.iloc[:1]]))
