"""From barcode-level QC to a graph of similar expression profiles."""

import pandas as pd
import scanpy as sc

SEED = 42
MIN_UMI = 600
GENE_RANGE = (300, 2100)
MAX_MT = 5


def keep_barcodes(obs, max_mt=MAX_MT):
    """Flag shallow, unusually complex and high mitochondrial profiles."""
    return (
        obs.total_counts.ge(MIN_UMI)
        & obs.n_genes_by_counts.between(*GENE_RANGE)
        & obs.pct_counts_mt.lt(max_mt)
    )


def quality(cells):
    """Compute quality metrics on the full count matrix, before any gene filtering."""
    cells.var["mt"] = cells.var_names.str.startswith("MT-")
    if not cells.var["mt"].any():
        raise ValueError("Expected human mitochondrial genes with an MT- prefix")
    sc.pp.calculate_qc_metrics(cells, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    obs = cells.obs[["total_counts", "n_genes_by_counts", "pct_counts_mt"]].copy()
    obs.index.name = "barcode"
    obs["keep"] = keep_barcodes(obs)
    return obs


def cluster(cells, qc, resolution=1.0):
    """Build the graph on variable genes. Keep all expressed genes for marker review."""
    if not cells.obs_names.equals(qc.index):
        raise ValueError("Barcode metadata do not align")
    data = cells[qc.keep.to_numpy()].copy()
    sc.pp.filter_genes(data, min_cells=3)
    sc.pp.normalize_total(data, target_sum=10_000)
    sc.pp.log1p(data)
    sc.pp.highly_variable_genes(data, flavor="seurat", n_top_genes=2000)
    hvg = data[:, data.var.highly_variable].copy()
    hvg.X = hvg.X.toarray()
    sc.pp.scale(hvg, max_value=10)
    sc.pp.pca(hvg, n_comps=30, svd_solver="arpack", random_state=SEED)
    data.obsm["X_pca"] = hvg.obsm["X_pca"]
    sc.pp.neighbors(data, n_neighbors=15, use_rep="X_pca", transformer="sklearn", random_state=SEED)
    sc.tl.leiden(
        data,
        flavor="igraph",
        directed=False,
        n_iterations=2,
        resolution=resolution,
        random_state=SEED,
    )
    sc.tl.umap(data, random_state=SEED)
    return data


def rank_markers(data):
    """Rank genes for each cluster against all remaining cells, descriptively."""
    sc.tl.rank_genes_groups(
        data, "leiden", method="wilcoxon", tie_correct=True, n_genes=30, use_raw=False
    )
    ranks = sc.get.rank_genes_groups_df(data, group=None)
    ranks = ranks.rename(columns={"group": "cluster", "names": "gene"})
    ranks["rank"] = ranks.groupby("cluster", observed=True).cumcount() + 1
    return ranks[["cluster", "rank", "gene", "scores", "logfoldchanges", "pvals_adj"]]


def marker_summary(data, genes):
    """Summarize log expression and nonzero fractions from the same cell matrix."""
    values = data[:, genes].to_df()
    groups = data.obs["leiden"]
    mean = values.groupby(groups, observed=True).mean()
    detected = values.gt(0).groupby(groups, observed=True).mean()
    return (
        pd.DataFrame({"mean_log": mean.stack(), "fraction": detected.stack()})
        .rename_axis(["cluster", "gene"])
        .reset_index()
    )
