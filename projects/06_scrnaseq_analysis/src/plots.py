"""Draw maps from the same embedding and keep composition denominators visible."""

import matplotlib.pyplot as plt
from matplotlib.ticker import StrMethodFormatter
import numpy as np

from portfolio import COLORS, CORAL, NAVY, TEAL, save
from .analysis import MIN_UMI, GENE_RANGE, MAX_MT


def violins(qc, path):
    fig, axes = plt.subplots(1, 3, figsize=(9.6, 4.6))
    measures = [
        ("total_counts", "Molecules", [MIN_UMI]),
        ("n_genes_by_counts", "Detected genes", GENE_RANGE),
        ("pct_counts_mt", "Mitochondrial RNA (%)", [MAX_MT]),
    ]
    for ax, (column, title, cutoffs) in zip(axes, measures, strict=True):
        for x, values, color in [(1, qc[column], NAVY), (2, qc.loc[qc.keep, column], TEAL)]:
            violin = ax.violinplot(values, [x], widths=0.84, showextrema=False)
            violin["bodies"][0].set(facecolor=color, alpha=0.78, edgecolor="none")
            lo, median, hi = values.quantile([0.25, 0.5, 0.75])
            ax.vlines(x, lo, hi, color="white", linewidth=2)
            ax.scatter(x, median, s=26, color="white", edgecolor=color, zorder=3)
        for cutoff in cutoffs:
            ax.axhline(cutoff, ls="--", lw=1, color=CORAL)
        if column != "pct_counts_mt":
            ax.set_yscale("log")
            ax.set_yticks(
                [500, 1000, 2000, 5000, 10000]
                if column == "total_counts"
                else [250, 500, 1000, 2000, 3000]
            )
            ax.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
            ax.minorticks_off()
        ax.set_title(title, fontsize=12)
        ax.set_xticks([1, 2], [f"All\n{len(qc):,}", f"Kept\n{qc.keep.sum():,}"])
        ax.set_xlim(0.35, 2.65)
    fig.supxlabel("Dashed lines mark filters   •   White points show medians", fontsize=10)
    save(fig, path)


def _embedding(ax, cells, group, palette):
    for label, color in palette.items():
        subset = cells.loc[cells[group] == label]
        ax.scatter(subset.umap_1, subset.umap_2, s=9, c=color, lw=0, alpha=0.82)
        if group == "cluster":
            x, y = subset[["umap_1", "umap_2"]].median()
            small = len(subset) < 50
            ax.annotate(
                str(label),
                xy=(x, y),
                xytext=(-17, 21) if small else (0, 0),
                textcoords="offset points",
                arrowprops={"arrowstyle": "-", "color": color} if small else None,
                ha="center",
                va="center",
                color=NAVY,
                fontweight="bold",
                bbox=dict(boxstyle="circle", fc="white", ec=color),
            )
    ax.set(xticks=[], yticks=[], xlabel="UMAP 1", ylabel="UMAP 2")
    ax.set_aspect("equal")
    ax.spines[:].set_visible(False)


def maps(cells, proportions, folder):
    colors = [*COLORS, "#B65A0A"]
    palette = dict(zip(proportions.index, colors))
    # Use the same hue for a cluster and its assigned identity, even if IDs change.
    cluster_colors = cells.groupby("cluster").cell_type.first().map(palette).to_dict()
    fig, ax = plt.subplots(figsize=(7.4, 5.3))
    _embedding(ax, cells, "cluster", cluster_colors)
    ax.set_title(f"Leiden communities   ·   {len(cells):,} blood cell profiles")
    save(fig, folder / "clusters.png")

    fig, (ax, bars) = plt.subplots(1, 2, figsize=(10.5, 5.2), width_ratios=[1.9, 1])
    _embedding(ax, cells, "cell_type", palette)
    ax.set_title("Blood cells grouped by marker expression", fontsize=13)
    locations = np.arange(len(proportions))
    pct = proportions.percent
    bars.barh(locations, pct, color=list(palette.values()), height=0.57)
    bars.set_yticks(locations, proportions.index)
    bars.set_xticks([])
    bars.set_xlim(0, pct.max() * 1.32)
    bars.tick_params(length=0)
    bars.invert_yaxis()
    bars.spines[:].set_visible(False)
    bars.set_title("Share of retained cells", fontsize=12)
    for y, value in enumerate(pct):
        bars.text(value + 0.5, y, f"{value:.1f}%", va="center", fontsize=10)
    save(fig, folder / "cell_types.png")


def marker_plot(evidence, labels, genes, path):
    averages = evidence.pivot(index="cluster", columns="gene", values="mean_log")
    fractions = evidence.pivot(index="cluster", columns="gene", values="fraction")
    order = sorted(labels, key=int)
    xx, yy = np.meshgrid(np.arange(len(genes)), np.arange(len(order)))
    fig, ax = plt.subplots(figsize=(11, 5.4))
    dots = ax.scatter(
        xx,
        yy,
        s=310 * fractions.loc[order, genes].to_numpy(),
        c=averages.loc[order, genes].to_numpy(),
        cmap="viridis",
        vmin=0,
    )
    ax.set_xticks(range(len(genes)), genes, rotation=50, ha="right", fontstyle="italic")
    ax.set_yticks(range(len(order)), [f"{i}   {labels[i]}" for i in order])
    ax.set_ylim(len(order) - 0.4, -0.6)
    ax.set_xlim(-0.6, len(genes) - 0.4)
    ax.tick_params(length=0)
    ax.set_axisbelow(True)
    ax.yaxis.grid(color="#E9EEF0", lw=0.7)
    ax.spines[:].set_visible(False)
    ax.set_title("Marker expression across Leiden communities", pad=16)
    fig.colorbar(dots, ax=ax, label="Mean log-normalized expression", shrink=0.83)
    for fraction in [0.1, 0.5, 1.0]:
        ax.scatter([], [], s=310 * fraction, color=NAVY, label=f"{fraction:.0%}")
    ax.legend(
        title="Cells with detectable RNA",
        ncols=3,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.26),
        fontsize=9,
    )
    save(fig, path)
