"""Distinguish missing data, frequency flags and submitted classifications."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from portfolio import TEAL, NAVY, BLUE, GOLD, CORAL, save

BANDS = ["BA1 range", "BS1 strong range", "BS1 supporting range", "Below BS1"]


def draw(frame, folder):
    x = frame.evidence.value_counts()
    funnel = pd.Series(
        {
            "ClinVar BRCA1 missense SNVs": len(frame),
            "Exact gnomAD exome match": frame.gnomad_filter.notna().sum(),
            "Matched and PASS": frame.gnomad_filter.eq("PASS").sum(),
            "Maximum FAF95 reported": x[BANDS].sum(),
            "At or above BS1 supporting": x[BANDS[:3]].sum(),
        }
    )
    fig, ax = plt.subplots(figsize=(8.7, 4.3))
    bars = ax.barh(funnel.index, funnel, color=[NAVY, BLUE, BLUE, TEAL, CORAL], height=0.62)
    ax.bar_label(bars, labels=[f"{n:,}" for n in funnel], padding=5, weight="bold")
    ax.set(xlabel="Distinct GRCh38 alleles", xlim=(0, 1.14 * len(frame)))
    ax.set_title("BRCA1   /   From submitted records to frequency flags")
    ax.invert_yaxis()
    save(fig, folder / "review.png")

    measured = frame.loc[frame.evidence.isin(BANDS)]
    fig, ax = plt.subplots(figsize=(8.6, 4.8))
    categories = measured.clinvar.replace(
        {
            "Conflicting_classifications_of_pathogenicity": "Conflicting",
            "Benign/Likely_benign": "Benign or likely benign",
            "Pathogenic/Likely_pathogenic": "Pathogenic or likely pathogenic",
        }
    ).str.replace("_", " ")
    table = pd.crosstab(categories, measured.evidence).reindex(columns=BANDS, fill_value=0)
    sns.heatmap(
        table,
        annot=True,
        fmt="d",
        cmap="crest",
        norm=None,
        cbar=False,
        ax=ax,
        linewidths=1,
        linecolor="white",
        xticklabels=["BA1", "BS1 strong", "BS1 supporting", "Below BS1"],
    )
    ax.tick_params(axis="both", length=0)
    ax.set_yticklabels(ax.get_yticklabels(), rotation=0)
    ax.set_xticklabels(ax.get_xticklabels(), rotation=0)
    ax.set(xlabel="Frequency band only", ylabel="")
    ax.set_title(f"ClinVar labels for {len(measured):,} evaluable alleles")
    save(fig, folder / "labels.png")

    fig, ax = plt.subplots(figsize=(8.6, 4.6))
    for band, color in zip(BANDS, [CORAL, GOLD, BLUE, TEAL], strict=True):
        sub = measured.loc[measured.evidence == band]
        ax.scatter(
            sub.pos / 1e6, sub.max_faf95, color=color, s=19, alpha=0.75, label=band, linewidths=0
        )
    for cutoff in [2e-5, 1e-4, 1e-3]:
        ax.axhline(cutoff, color=NAVY, lw=0.8, ls=":")
    ax.set_yscale("log")
    ax.set(
        xlabel="Chromosome 17 position (Mb, GRCh38)", ylabel="Maximum filtering allele frequency"
    )
    ax.set_title("Where do higher frequency alleles occur?")
    ax.legend(loc="upper left", bbox_to_anchor=(1, 1))
    ax.set_xticks(np.arange(43.05, 43.18, 0.025))
    save(fig, folder / "positions.png")
