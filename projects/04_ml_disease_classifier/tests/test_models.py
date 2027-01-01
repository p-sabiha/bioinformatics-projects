from importlib import import_module
from pathlib import Path

import numpy as np
import pytest

model = import_module("projects.04_ml_disease_classifier.src.classify")
cohort = import_module("projects.04_ml_disease_classifier.src.cohort")
fix = Path(__file__).parent / "fixtures"


def test_reserved_subject_has_no_influence_on_scaling():
    X, y = cohort.load(fix / "cohort.tsv", fix / "platform.tsv")
    info = cohort.metadata(fix / "cohort.tsv")
    train, test, labels, truth = model.split(X, y, info)
    assert list(test.index) == ["GSM2631312"]
    assert not set(labels.index) & set(truth.index)
    pipe = model.models()["L1"][:3].fit(train)
    assert pipe[-1].mean_ == pytest.approx(train.mean().values)
    assert not (pipe[-1].mean_ == X.mean().values).all()
    with pytest.raises(ValueError, match="Ambiguous"):
        model.split(X, y.iloc[::-1], info)


def test_interventional_shap_reconstructs_held_out_log_odds():
    X, y = cohort.load(fix / "cohort.tsv", fix / "platform.tsv")
    train, test, labels, _ = model.split(X, y, cohort.metadata(fix / "cohort.tsv"))
    # The real excerpt has two development participants and only two genes.
    # Bypass the ANOVA screen and relax the penalty to exercise nonzero effects.
    pipe = model.models()["L1"].set_params(selectkbest="passthrough", logisticregression__C=10)
    pipe.fit(train, labels)
    result = model.linear_shap(pipe, train, test)
    assert result.values.index.equals(test.index)
    assert result.values.columns.equals(train.columns)
    assert result.values.abs().sum().sum() > 0
    assert result.base_log_odds == pytest.approx(pipe.decision_function(train).mean())
    np.testing.assert_allclose(
        result.base_log_odds + result.values.sum(axis=1), pipe.decision_function(test), atol=1e-10
    )
    with pytest.raises(ValueError, match="overlaps"):
        model.linear_shap(pipe, X, test)
