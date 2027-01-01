"""Use raw integer observations for inference and a separate VST for exploration."""

import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats


def quality(counts):
    x = counts.to_numpy()
    if not np.isfinite(x).all() or (x < 0).any() or not np.equal(x, np.floor(x)).all():
        raise ValueError("Expected nonnegative integer counts")
    if not counts.index.is_unique or not counts.columns.is_unique:
        raise ValueError("Repeated sample or feature")
    return pd.DataFrame({"library": counts.sum(axis=1), "detected": counts.gt(0).mean(axis=1)})


def fit(counts, meta, case, control):
    if not counts.index.equals(meta.index):
        raise ValueError("Misaligned metadata")
    keep = counts.ge(10).sum() >= meta.condition.value_counts().min()
    design = "~ donor + condition" if "donor" in meta else "~ condition"
    dds = DeseqDataSet(
        counts=counts.loc[:, keep], metadata=meta, design=design, n_cpus=3, quiet=True
    )
    dds.deseq2()
    stats = DeseqStats(
        dds,
        contrast=["condition", case, control],
        alpha=0.05,
        independent_filter=True,
        n_cpus=3,
        quiet=True,
    )
    stats.summary()
    table = stats.results_df.sort_values("padj")
    normalized = pd.DataFrame(
        dds.layers["normed_counts"], index=dds.obs_names, columns=dds.var_names
    )
    dds.vst(use_design=False)
    vst = pd.DataFrame(dds.layers["vst_counts"], index=dds.obs_names, columns=dds.var_names)
    return table.rename_axis("gene"), vst, normalized


def hits(table):
    return table.loc[table.padj.lt(0.05) & table.log2FoldChange.abs().ge(1)]


def paired_values(normalized, meta, genes):
    """Match each donor's two samples by ID before arranging values side by side."""
    if not normalized.index.equals(meta.index):
        raise ValueError("Misaligned metadata")
    values = normalized.loc[:, genes].join(meta[["donor", "condition"]])
    long = values.melt(id_vars=["donor", "condition"], var_name="gene")
    pairs = long.pivot(index=["gene", "donor"], columns="condition", values="value")
    pairs = pairs.loc[:, ["Nontumor", "Cancer"]]
    if pairs.isna().any().any():
        raise ValueError("A matched measurement is missing")
    return pairs.rename_axis(columns=None).reset_index()
