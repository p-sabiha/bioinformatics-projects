"""Separate pose recovery from discrimination and within-group ranking."""

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
from scipy.stats import spearmanr


def controls(scores):
    """The two groups are intentionally separated in activity, even before docking."""
    candidate = scores.group.eq("candidate")
    strong = scores.loc[candidate]
    auc = roc_auc_score(candidate, -scores.score)
    # Exploratory control chosen after seeing the library's flexibility imbalance.
    # Use only the 2D descriptor, ranking compounds with fewer rotatable bonds first.
    flexibility_auc = roc_auc_score(candidate, -scores.rotatable)
    top_rate = scores.nsmallest(10, "score").group.eq("candidate").mean()
    # Positive correlation means better docking scores accompany lower IC50 values.
    rho = spearmanr(strong.score, strong.ic50_nm).statistic
    return pd.DataFrame(
        [
            ("ROC AUC", auc, 0.5, "Constant prediction"),
            ("Candidate fraction in first ten", top_rate, candidate.mean(), "Expected at random"),
            ("Spearman rho within candidates", rho, 0, "Expected at random"),
            (
                "ROC AUC by fewer rotatable bonds (post hoc)",
                flexibility_auc,
                0.5,
                "Constant prediction",
            ),
        ],
        columns=["measure", "observed", "baseline", "reference"],
    )


def plot_activity(scores, figures):
    import matplotlib.pyplot as plt
    from portfolio import save, TEAL, CORAL

    fig, ax = plt.subplots(figsize=(8.3, 5))
    for name, color in [("candidate", TEAL), ("decoy", CORAL)]:
        subset = scores.loc[scores.group == name]
        ax.scatter(
            subset.score,
            np.log10(subset.ic50_nm),
            label=name,
            color=color,
            s=30,
            alpha=0.72,
            edgecolor="white",
            linewidth=0.4,
        )
    ax.axhspan(3, 4, color="#EEF2F6", zorder=0)
    ax.text(
        0.5,
        3.5,
        "Excluded by activity thresholds",
        ha="center",
        va="center",
        transform=ax.get_yaxis_transform(),
        fontsize=9,
    )
    ax.set(xlabel="Vina score (kcal/mol)", ylabel="log₁₀ measured IC₅₀ (nM)")
    ax.set_title("Does the ranking follow measured activity?")
    ax.legend(loc="upper left", bbox_to_anchor=(1, 1), borderaxespad=0)
    save(fig, figures / "activity.png")
