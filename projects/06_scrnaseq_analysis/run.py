"""Analyze the unnormalized 10x PBMC3k matrix, without precomputed clusters."""

import os

os.environ.setdefault("NUMBA_NUM_THREADS", "2")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MPLBACKEND", "Agg")

from data.download import HERE, download
from portfolio import style
from src.analysis import cluster, keep_barcodes, marker_summary, quality, rank_markers
from src.annotation import PANEL, annotate, summarize
from src.plots import maps, marker_plot, violins


def main():
    style()
    tables = HERE.parent / "results/tables"
    figures = tables.parent / "figures"
    tables.mkdir(parents=True, exist_ok=True)
    raw = download()
    qc = quality(raw)
    qc.to_csv(tables / "qc.csv", float_format="%.7g")
    for threshold in (4, 5, 6):
        print("Mitochondrial cutoff (%)", threshold, "retained", keep_barcodes(qc, threshold).sum())
    data = cluster(raw, qc)
    print(data.shape, "retained,", data.var.highly_variable.sum(), "variable genes")
    evidence = marker_summary(data, PANEL)
    labels = annotate(evidence)
    evidence["cell_type"] = evidence.cluster.map(labels)
    evidence.to_csv(tables / "marker_evidence.csv", index=False, float_format="%.7g")

    cells = qc.loc[data.obs_names].drop(columns="keep")
    cells["cluster"] = data.obs.leiden.astype(str)
    cells["cell_type"] = cells.cluster.map(labels)
    cells[["umap_1", "umap_2"]] = data.obsm["X_umap"]
    cells.to_csv(tables / "cells.csv", index_label="barcode", float_format="%.7g")
    proportions = summarize(cells)
    proportions.to_csv(tables / "proportions.csv", float_format="%.7g")
    print(proportions)
    violins(qc, figures / "qc.png")
    maps(cells, proportions, figures)
    marker_plot(evidence, labels, PANEL, figures / "markers.png")
    ranks = rank_markers(data)
    ranks.to_csv(tables / "ranked_markers.csv", index=False, float_format="%.7g")


if __name__ == "__main__":
    main()
