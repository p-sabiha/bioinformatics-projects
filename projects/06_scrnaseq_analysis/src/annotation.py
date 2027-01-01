"""Manual marker criteria for PBMC3k, independent of arbitrary cluster numbers."""

import pandas as pd

PANEL = [
    "CD3D",
    "CCR7",
    "IL7R",
    "S100A4",
    "CD8A",
    "NKG7",
    "GNLY",
    "MS4A1",
    "CD79A",
    "LYZ",
    "CD14",
    "S100A8",
    "FCGR3A",
    "MS4A7",
    "FCER1A",
    "CST3",
    "PPBP",
    "PF4",
]


def interpret(f):
    """Use fractions of cells expressing a marker in each community, not single cells."""
    if f.PPBP > 0.7 and f.PF4 > 0.7:
        return "Platelet-like"
    if f.MS4A1 > 0.5 and f.CD79A > 0.5:
        return "B cells"
    if f.CST3 > 0.8 and f.LYZ > 0.8:
        if f.FCER1A > 0.5:
            return "Dendritic-like"
        if f.FCGR3A > 0.5 and f.MS4A7 > 0.5:
            return "FCGR3A+ monocytes"
        if f.CD14 > 0.5 and f.S100A8 > 0.7:
            return "CD14+ monocytes"
    if f.NKG7 > 0.7 and f.GNLY > 0.7 and f.CD3D < 0.3:
        return "Natural killer"
    if f.CD3D > 0.7:
        if f.NKG7 > 0.7 and f.CD8A > 0.3:
            return "Cytotoxic T"
        if f.IL7R > 0.4 and f.CCR7 > 0.35:
            return "CCR7-rich T"
        if f.IL7R > 0.5 and f.S100A4 > 0.8:
            return "IL7R-rich T"
    return "Unresolved"


def annotate(evidence):
    fractions = evidence.pivot(index="cluster", columns="gene", values="fraction")
    if fractions[PANEL].isna().any().any():
        raise ValueError("Marker evidence is incomplete")
    return fractions.apply(interpret, axis=1).to_dict()


def summarize(cells):
    """Use all retained barcodes, including any unresolved groups, as denominator."""
    counts = cells.cell_type.value_counts()
    return pd.DataFrame({"cells": counts, "percent": 100 * counts / len(cells)})
