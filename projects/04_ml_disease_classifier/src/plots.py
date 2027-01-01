"""Held-out performance, validation permutation importance and test SHAP values."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from sklearn.metrics import confusion_matrix, precision_recall_curve, roc_curve

from portfolio import BLUE, CORAL, NAVY, TEAL, save, style

MODELS = {
    "Majority": ("Majority baseline", "#718290", "--"),
    "L1": ("L1 logistic regression", TEAL, "-"),
    "Forest": ("Random forest", CORAL, (0, (5, 2))),
    "Boost": ("Gradient boosting", BLUE, (0, (1, 2))),
}


def _curves(predictions, scores, folder):
    actual = predictions["actual"]
    for measure in ("auc", "ap"):
        roc = measure == "auc"
        fig, ax = plt.subplots(figsize=(8.4, 4.8))
        for name, (label, color, line) in MODELS.items():
            legend = f"{label}   {scores.loc[name, measure]:.3f}"
            if roc:
                x, y, _ = roc_curve(actual, predictions[name])
            elif name == "Majority":
                # With a constant score, retrieving all samples gives prevalence as precision.
                x, y = [0, 1], [actual.mean()] * 2
            else:
                precision, recall, _ = precision_recall_curve(actual, predictions[name])
                x, y = recall, precision
            ax.plot(
                x,
                y,
                drawstyle="default" if roc else "steps-post",
                label=legend,
                color=color,
                linestyle=line,
                lw=2.3 if name != "Majority" else 1.5,
            )
        ax.set_title("ROC on the test set" if roc else "Precision and recall on the test set")
        ax.set(
            xlabel="False positive rate" if roc else "Recall",
            ylabel="True positive rate" if roc else "Precision",
            xlim=(-0.02, 1.02),
            ylim=(-0.02, 1.02),
        )
        ax.set_axisbelow(True)
        ax.grid(color="#E2E9EE", linewidth=0.7)
        ax.legend(
            title="ROC area" if roc else "Average precision",
            title_fontproperties={"weight": "bold"},
            alignment="left",
            loc="center left",
            bbox_to_anchor=(1.01, 0.5),
            labelspacing=1.1,
        )
        save(fig, folder / ("roc.png" if roc else "pr.png"))


def _confusion(predictions, scores, folder):
    actual = predictions["actual"]
    # Use the same colour scale in all four panels, even for a one-class predictor.
    maximum = actual.value_counts().max()
    cmap = LinearSegmentedColormap.from_list("counts", ["#F0F5F6", TEAL, NAVY])
    fig, axes = plt.subplots(1, len(MODELS), figsize=(10.5, 3.4), sharey=True)
    fig.suptitle("Test set classifications at a 50% probability threshold", weight="bold")
    for ax, (name, (label, _, _)) in zip(axes, MODELS.items(), strict=True):
        counts = confusion_matrix(actual, predictions[name] >= 0.5, labels=[0, 1])
        ax.imshow(counts, cmap=cmap, vmin=0, vmax=maximum)
        for (row, col), number in np.ndenumerate(counts):
            color = "white" if number >= maximum * 0.45 else NAVY
            ax.text(
                col,
                row,
                str(number),
                ha="center",
                va="center",
                color=color,
                fontsize=16,
                weight="bold",
            )
        ax.set_xticks([0, 1], ["Healthy", "Case"])
        ax.set_yticks([0, 1], ["Healthy", "Case"])
        ax.set_title(
            f"{label}\n{scores.loc[name, 'accuracy']:.1%} accuracy",
            loc="center",
            fontsize=11,
            pad=8,
        )
        ax.tick_params(length=0)
        ax.spines[:].set_visible(False)
    axes[0].set_ylabel("Observed")
    fig.supxlabel("Predicted", fontsize=10)
    save(fig, folder / "confusion.png")


def _importance(importance, folder):
    genes = importance.head(20).iloc[::-1]
    fig, ax = plt.subplots(figsize=(8.4, 7.1))
    y = np.arange(len(genes))
    ax.axvline(0, color=NAVY, linewidth=0.9)
    ax.errorbar(
        genes["mean"],
        y,
        xerr=genes["sd"],
        fmt="o",
        color=TEAL,
        ecolor="#719598",
        capsize=3,
        markersize=6,
    )
    ax.set_yticks(y, genes["gene"])
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#E2E9EE", linewidth=0.7)
    ax.set_title("Which genes affect L1 predictions most?")
    ax.set_xlabel("Increase in validation Brier loss after permutation (mean ± 1 SD)")
    ax.tick_params(axis="y", length=0)
    save(fig, folder / "importance.png")


def plot(predictions, scores, importance, folder):
    """Save ROC, precision–recall, confusion matrices and top gene effects."""
    style()
    _curves(predictions, scores, folder)
    _confusion(predictions, scores, folder)
    _importance(importance, folder)


def plot_shap(attribution, genes, folder):
    """Stack nearby points vertically without moving their log-odds coordinates."""
    fig, ax = plt.subplots(figsize=(9.3, 7.8))
    cmap = LinearSegmentedColormap.from_list("expression", [BLUE, "#B1C1CC", CORAL])
    ax.axvline(0, color=NAVY, lw=0.9)
    width = np.ptp(attribution.values[genes].to_numpy()) / 90
    for row, gene in enumerate(genes[::-1]):
        effects = attribution.values[gene]
        groups = effects.groupby((effects / width).round() if width else effects)
        offsets = groups.cumcount() - (groups.transform("size") - 1) / 2
        step = min(0.145, 0.38 / max(1, offsets.abs().max()))
        dots = ax.scatter(
            effects,
            row + offsets * step,
            c=attribution.expression[gene],
            cmap=cmap,
            vmin=-2,
            vmax=2,
            s=17,
            alpha=0.88,
            edgecolors="none",
        )
    ax.set_yticks(np.arange(len(genes)), genes[::-1])
    ax.set_ylim(-0.8, len(genes) - 0.2)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#E2E9EE", linewidth=0.7)
    ax.tick_params(axis="y", length=0)
    ax.set_title("How individual genes shift the L1 model’s test predictions")
    ax.set_xlabel("Interventional SHAP value in log odds  ·  positive favours Parkinson’s")
    scale = fig.colorbar(dots, ax=ax, aspect=30, shrink=0.58, pad=0.04, extend="both")
    scale.set_label("Expression relative to training mean (SD)")
    scale.outline.set_visible(False)
    save(fig, folder / "shap_summary.png")
