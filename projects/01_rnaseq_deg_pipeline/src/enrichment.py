"""Offline gene-set tests with a measured background and a signed gene ranking."""

from hashlib import sha256
from pathlib import Path

import gseapy as gp
import numpy as np
import pandas as pd
import requests
from scipy.stats import false_discovery_control

BASE = "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName="
LIBRARIES = {
    "GO BP": (
        "GO_Biological_Process_2025",
        "0fc02458765cfce6c9348dce9f7a9397c6caf7c09ba318f468135d7ac60342ee",
    ),
    "KEGG": (
        "KEGG_2021_Human",
        "566763b3402ee1f06612cc48b57e2a0f3f92a9a9e7d1871cc2da9f940e2d609a",
    ),
}


def download_libraries(data_dir):
    """Check both cached and downloaded files against the verified GMT releases."""
    data_dir = Path(data_dir)
    data_dir.mkdir(parents=True, exist_ok=True)
    for name, digest in LIBRARIES.values():
        path = data_dir / f"{name}.gmt"
        if path.exists():
            content = path.read_bytes()
        else:
            response = requests.get(BASE + name, timeout=90)
            response.raise_for_status()
            content = response.content
        if sha256(content).hexdigest() != digest:
            raise ValueError(f"Check the source or local copy of {name} before continuing")
        if not path.exists():
            path.write_bytes(content)


def read_sets(path, universe):
    """Read tab-separated term, description and gene symbols. Count each member once."""
    sets = {}
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        term, _, *genes = line.split("\t")
        measured = sorted(universe.intersection(genes))
        if 15 <= len(measured) <= 500:
            sets[term] = measured
    if not sets:
        raise ValueError(f"No usable gene sets in {path}. Check the gene identifiers.")
    return sets


def overrepresentation(sets, selected, universe, library):
    """Compare the DEG fraction in each term with the DEG fraction in the experiment."""
    frame = pd.DataFrame(index=pd.Index(sets.keys(), name="term"))
    frame["library"] = library
    frame["size"] = [len(genes) for genes in sets.values()]
    frame["count"] = [len(selected.intersection(genes)) for genes in sets.values()]
    frame["pvalue"] = 1.0
    if frame["count"].any():
        hits = gp.enrich(
            gene_list=sorted(selected),
            gene_sets=sets,
            background=sorted(universe),
            outdir=None,
            no_plot=True,
        ).results
        frame.loc[hits["Term"], "pvalue"] = hits["P-value"].to_numpy()
    # GSEApy omits zero-hit terms. Keep them with p=1 in this library's BH correction.
    frame["fdr"] = false_discovery_control(frame["pvalue"], method="bh")
    expected = frame["size"] * len(selected) / len(universe)
    frame["fold"] = frame["count"] / expected if selected else np.nan
    return frame.reset_index()


def analyze(ranks, selected, data_dir, tables_dir, *, eligible=None):
    """Run GO and KEGG overlap tests, then use the full Wald ranking for KEGG GSEA.

    Pass eligible to restrict the overlap test to genes with an adjusted p-value.
    Independently filtered genes can still have valid Wald statistics for GSEA.
    """
    ranks = ranks.dropna().sort_values(ascending=False, kind="stable")
    if not ranks.index.is_unique or not np.isfinite(ranks).all():
        raise ValueError("Expected one finite Wald statistic per gene symbol")
    universe = set(ranks.index) if eligible is None else set(eligible)
    selected = set(selected)
    if not selected <= universe <= set(ranks.index):
        raise ValueError("Selected genes must be eligible and eligible genes must be ranked")

    tables_dir = Path(tables_dir)
    tables_dir.mkdir(parents=True, exist_ok=True)
    results = []
    for library, (name, _) in LIBRARIES.items():
        sets = read_sets(Path(data_dir) / f"{name}.gmt", universe)
        results.append(overrepresentation(sets, selected, universe, library))
    ora = pd.concat(results).sort_values(["fdr", "pvalue", "term"], ignore_index=True)
    ora.to_csv(tables_dir / "enrichment.csv", index=False, float_format="%.8g")

    kegg = Path(data_dir) / f"{LIBRARIES['KEGG'][0]}.gmt"
    gsea = gp.prerank(
        rnk=ranks.rename("stat").rename_axis("gene").reset_index(),
        gene_sets=read_sets(kegg, set(ranks.index)),
        min_size=15,
        max_size=500,
        permutation_num=1000,
        seed=42,
        threads=1,
        ascending=None,
        outdir=None,
        no_plot=True,
    ).res2d
    gsea.sort_values(["FDR q-val", "Term"]).to_csv(tables_dir / "gsea.csv", index=False)
    return ora
