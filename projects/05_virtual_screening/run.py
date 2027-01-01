from data.download import DATA, download
from portfolio import save, style
from src.screen import dock, write_pose
from src.render import render
from src.validation import controls, plot_activity
import pandas as pd
import matplotlib.pyplot as plt


def summarize(scores, rmsd):
    tables = DATA.parent / "results/tables"
    figures = tables.parent / "figures"
    tables.mkdir(parents=True, exist_ok=True)
    scores = scores.sort_values(["score", "id"])
    scores.to_csv(tables / "screen.csv", index=False, float_format="%.7g")
    checks = controls(scores)
    checks.to_csv(tables / "validation.csv", index=False)
    print(checks.to_string(index=False))
    plot_activity(scores, figures)
    top = scores.head(10)
    top.to_csv(tables / "top10.csv", index=False, float_format="%.7g")
    fig, ax = plt.subplots()
    for group, subset in scores.groupby("group"):
        ax.hist(
            subset.score,
            bins=16,
            range=(scores.score.min(), scores.score.max()),
            alpha=0.7,
            weights=[100 / len(subset)] * len(subset),
            label=f"{group} (n={len(subset)})",
        )
    ax.set(xlabel="Vina score (kcal/mol)", ylabel="Fraction of group (%)")
    ax.set_title("Can docking distinguish stronger CDK2 binders?")
    ax.legend()
    save(fig, figures / "scores.png")
    for ident in top.id:
        write_pose(DATA / f"poses/{ident}_out.pdbqt", DATA / f"poses/{ident}.sdf")
    render(DATA, figures, list(top.id), rmsd)


def main():
    style()
    results, score, error, preparation = dock(DATA, *download())
    tables = DATA.parent / "results/tables"
    tables.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(preparation).to_csv(tables / "preparation.csv", index=False)
    pd.DataFrame([dict(ligand="SU9", score=score, rmsd=error)]).to_csv(
        tables / "control.csv", index=False
    )
    summarize(pd.DataFrame(results), error)


if __name__ == "__main__":
    main()
