"""Sampling uncertainty for fixed predictions on the held-out participants."""

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score


def auc_intervals(predictions, draws=10_000, seed=42):
    """Stratified participant bootstrap with the same sampled rows for each model."""
    y = predictions["actual"]
    scores = predictions.drop(columns="actual")
    if not y.index.is_unique or set(y) != {0, 1}:
        raise ValueError("Expected distinct participants with both case and control labels")
    if not np.isfinite(scores.to_numpy()).all():
        raise ValueError("Every participant needs a finite score for each model")

    rng = np.random.default_rng(seed)
    cases = np.flatnonzero(y == 1)
    controls = np.flatnonzero(y == 0)
    case_rows = rng.choice(cases, size=(draws, len(cases)), replace=True)
    control_rows = rng.choice(controls, size=(draws, len(controls)), replace=True)

    records = []
    for model, column in scores.items():
        values = column.to_numpy()
        # Within each draw, compare every sampled case with every sampled control.
        # A strict win earns one point, a tie earns half, and a loss earns zero.
        positive = values[case_rows][:, :, None]
        negative = values[control_rows][:, None, :]
        wins = (positive > negative).mean(axis=(1, 2))
        ties = (positive == negative).mean(axis=(1, 2))
        lower, upper = np.quantile(wins + 0.5 * ties, [0.025, 0.975])
        records.append(
            dict(
                model=model,
                auc=roc_auc_score(y, values),
                lower_95=lower,
                upper_95=upper,
                cases=len(cases),
                controls=len(controls),
                draws=draws,
                seed=seed,
            )
        )
    return pd.DataFrame(records).set_index("model")
