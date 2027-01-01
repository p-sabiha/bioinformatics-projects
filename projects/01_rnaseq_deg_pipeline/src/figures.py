import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
from sklearn.decomposition import PCA
from portfolio import save, TEAL, CORAL, NAVY


def sample_plots(qc, vst, folder):
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.3))
    groups = sorted(qc.condition.unique())
    palette = dict(zip(groups, [CORAL, TEAL], strict=True))
    for ax, column, factor, title in zip(
        axes,
        ["library", "detected"],
        [1e-6, 100],
        ["Library size (millions)", "Genes detected (%)"],
    ):
        ax.bar(qc.index, qc[column] * factor, color=qc.condition.map(palette))
        ax.tick_params(axis="x", rotation=90)
        ax.set_title(title)
    save(fig, folder / "qc.png")
    pca = PCA(n_components=2, svd_solver="full")
    coords = pca.fit_transform(vst)
    fig, ax = plt.subplots()
    for group, color in palette.items():
        pts = coords[qc.condition.eq(group)]
        ax.scatter(*pts.T, color=color, s=80, label=group)
    ax.legend()
    v = pca.explained_variance_ratio_
    ax.set(xlabel=f"PC1 ({v[0]:.1%})", ylabel=f"PC2 ({v[1]:.1%})")
    ax.set_title("Sample variation across expressed genes")
    save(fig, folder / "pca.png")
    fig, ax = plt.subplots(figsize=(7.5, 6))
    sns.heatmap(vst.T.corr(), cmap="crest", square=True, ax=ax, cbar_kws={"label": "Pearson r"})
    ax.set_title("Correlation of variance-stabilized profiles")
    save(fig, folder / "correlation.png")


def gene_plots(table, vst, folder, contrast):
    x = table.log2FoldChange
    score = -np.log10(table.padj.clip(lower=1e-300))
    called = table.padj.lt(0.05) & x.abs().ge(1)
    color = np.select([called & (x > 0), called & (x < 0)], [CORAL, TEAL], "#BDCAD3")
    for name, xx, yy, xlabel, ylabel, title in [
        ("volcano", x, score, "log₂ fold change", "−log₁₀ adjusted P", contrast),
        (
            "ma",
            np.log10(table.baseMean),
            x,
            "log₁₀ mean normalized count",
            "log₂ fold change",
            "Effect size across expression levels",
        ),
    ]:
        fig, ax = plt.subplots(figsize=(8, 5.2))
        ax.scatter(xx[::-1], yy[::-1], c=color[::-1], s=9, alpha=0.66, linewidths=0)
        ax.set(xlabel=xlabel, ylabel=ylabel)
        ax.set_title(title)
        if name == "volcano":
            ax.axhline(-np.log10(0.05), color=NAVY, linestyle=":", lw=0.8)
            for cutoff in [-1, 1]:
                ax.axvline(cutoff, color=NAVY, linestyle=":", lw=0.8)
            used = []
            for gene in score.nlargest(60).index:
                a, b = xx[gene], yy[gene]
                if not any(
                    abs(a - i) < 0.16 * np.ptp(xx) and abs(b - j) < 0.065 * score.max()
                    for i, j in used
                ):
                    ax.annotate(gene, (a, b), xytext=(4, 2), textcoords="offset points", fontsize=9)
                    used.append((a, b))
                if len(used) == 6:
                    break
            ax.margins(0.14, 0.08)
        else:
            ax.axhline(0, color=NAVY, lw=0.7)
        save(fig, folder / f"{name}.png")
    observed = vst[table.head(20).index]
    fig, ax = plt.subplots(figsize=(8, 6.4))
    sns.heatmap(
        ((observed - observed.mean()) / observed.std()).T,
        cmap=sns.diverging_palette(175, 12, as_cmap=True),
        center=0,
        ax=ax,
        cbar_kws={"label": "Within-gene z score"},
    )
    ax.set_title("Top 20 genes by adjusted P")
    save(fig, folder / "heatmap.png")


def pathways(ora, folder):
    top = ora[ora["count"] > 0].groupby("library").head(6).iloc[::-1]
    fig, ax = plt.subplots(figsize=(10.8, 5.1))
    s = ax.scatter(
        top.fold,
        range(len(top)),
        s=35 + 170 * top["count"] / top["count"].max(),
        c=-np.log10(top.fdr.clip(lower=1e-300)),
        cmap="viridis",
    )
    ax.set_yticks(
        range(len(top)), [f"{library}  ·  {t[:57]}" for library, t in zip(top.library, top.term)]
    )
    fig.colorbar(s, ax=ax, label="−log₁₀ FDR")
    ax.set_xlabel("Fold enrichment  ·  larger circles indicate more genes")
    ax.set_title("Pathway overlap")
    save(fig, folder / "enrichment.png")


def paired_plot(pairs, markers, folder):
    """One line per participant, with a shared scale across all three genes."""
    fig, axes = plt.subplots(1, len(markers), sharex=True, sharey=True, figsize=(10.4, 5.2))
    for ax, gene in zip(axes, markers, strict=True):
        block = pairs.loc[pairs.gene == gene].sort_values("donor", key=lambda d: d.astype(int))
        positions = np.arange(len(block))
        normal = np.log2(1 + block.Nontumor)
        cancer = np.log2(1 + block.Cancer)
        ax.hlines(positions, normal, cancer, color="#8BA2B3", lw=2)
        ax.scatter(normal, positions, s=55, color=TEAL, label="Non-tumor", zorder=3)
        ax.scatter(cancer, positions, s=55, color=CORAL, marker="D", label="Tumor", zorder=3)
        ax.set_yticks(positions, block.donor)
        ax.set_xticks(range(0, 15, 2))
        ax.set_xlim(-0.7, 14.5)
        ax.grid(axis="x", color="#E2E9EE", lw=0.75)
        ax.tick_params(length=0, pad=6)
        ax.set_title(gene, loc="center", fontstyle="italic")
        ax.spines[["left", "bottom"]].set_visible(False)
    axes[0].invert_yaxis()
    axes[0].set_ylabel("Donor")
    fig.supxlabel("log₂ (normalized count + 1)", fontsize=11)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside upper center", ncols=2, fontsize=11)
    save(fig, folder / "paired_counts.png")
