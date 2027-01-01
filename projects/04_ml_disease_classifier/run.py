from pathlib import Path
from data.download import download, parkinson_genes
from portfolio import style
from src.cohort import load, metadata
from src.classify import evaluate
from src.plots import plot, plot_shap
from src.uncertainty import auc_intervals


def main():
    style()
    results = Path(__file__).resolve().parent / "results"
    tables = results / "tables"
    tables.mkdir(exist_ok=True, parents=True)
    paths = download()
    X, y = load(*paths)
    print(X.shape, y.value_counts())
    predictions, scores, folds, importance, attribution = evaluate(X, y, metadata(paths[0]))
    predictions.to_csv(tables / "predictions.csv", index_label="GSM", float_format="%.10g")
    auc_intervals(predictions).to_csv(tables / "auc_intervals.csv", float_format="%.10g")
    scores.to_csv(tables / "test.csv", index_label="model")
    folds.to_csv(tables / "folds.csv", index=False)
    pathway = parkinson_genes()
    importance["KEGG_Parkinson"] = importance.gene.isin(pathway)
    importance.to_csv(tables / "importance.csv", index=False)
    values = attribution.values
    values.assign(base_log_odds=attribution.base_log_odds).to_csv(
        tables / "shap_values.csv", index_label="GSM"
    )
    summary = (
        values.abs().mean().sort_values(ascending=False, kind="stable").to_frame("mean_abs_shap")
    )
    summary["KEGG_Parkinson"] = summary.index.isin(pathway)
    summary.to_csv(tables / "shap_summary.csv", index_label="gene")
    print(folds.groupby("model")[["auc", "ap", "accuracy"]].mean(), scores, importance, sep="\n")
    plot(predictions, scores, importance, results / "figures")
    plot_shap(attribution, summary.head(20).index, results / "figures")


if __name__ == "__main__":
    main()
