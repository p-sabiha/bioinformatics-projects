from data.download import download, HERE
from portfolio import style
from src.inputs import read_geo
from src.differential import quality, fit, hits, paired_values
from src.enrichment import analyze
from src.figures import sample_plots, gene_plots, pathways, paired_plot


def main():
    style()
    tables = HERE.parent / "results/tables"
    tables.mkdir(parents=True, exist_ok=True)
    figures = tables.parent / "figures"
    counts, meta = read_geo(*download())
    qc = meta.join(quality(counts))
    qc.to_csv(tables / "samples.csv")
    table, vst, normalized = fit(counts, meta, "Cancer", "Nontumor")
    table.to_csv(tables / "differential.csv", float_format="%.8g")
    selected = hits(table)
    selected.to_csv(tables / "hits.csv", float_format="%.8g")
    print(len(table), "tested,", len(selected), "hits")
    sample_plots(qc, vst, figures)
    gene_plots(table, vst, figures, "Colon cancer versus paired non-tumor tissue")
    # Chosen after inspecting the differential results, for description only.
    markers = ["MMP7", "COL11A1", "SFRP1"]
    pairs = paired_values(normalized, meta, markers)
    pairs.to_csv(tables / "paired_counts.csv", index=False, float_format="%.8g")
    paired_plot(pairs, markers, figures)
    ora = analyze(table.stat, selected.index, HERE, tables, eligible=table.padj.dropna().index)
    pathways(ora, figures)


if __name__ == "__main__":
    main()
