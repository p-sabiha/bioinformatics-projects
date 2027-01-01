"""Read-only Streamlit viewer. All inputs are committed result tables."""

from pathlib import Path
import numpy as np
import pandas as pd
import plotly.express as px
import streamlit as st

ROOT = Path(__file__).resolve().parents[1]
STUDIES = {
    "Paired RNA-seq": "projects/01_rnaseq_deg_pipeline",
    "Variant calling": "projects/02_variant_calling_nextflow",
    "Variant interpretation": "projects/03_clinical_variant_interpretation",
    "Parkinson’s classifier": "projects/04_ml_disease_classifier",
    "CDK2 docking": "projects/05_virtual_screening",
    "Single-cell atlas": "projects/06_scrnaseq_analysis",
}
COLORS = [
    "#087E78",
    "#D4553A",
    "#386DB2",
    "#D69220",
    "#8054A4",
    "#649641",
    "#AD4678",
    "#5495A8",
    "#18324B",
]


def plot(fig):
    fig.update_layout(height=465, margin=dict(t=20, l=15, b=15, r=15), legend_title_text="")
    st.plotly_chart(fig, theme=None, config={"displaylogo": False})


def choose(frame, column, label):
    options = sorted(frame[column].dropna().unique())
    selected = st.multiselect(label, options, placeholder="All groups")
    return frame[frame[column].isin(selected)] if selected else frame


def render(folder, name):
    def read(filename):
        return pd.read_csv(folder / "tables" / f"{filename}.csv")

    if name == "Paired RNA-seq":
        frame = read("differential").dropna(subset=["padj"]).copy()
        left, right = st.columns(2)
        threshold = left.selectbox("Adjusted P below", [0.01, 0.05, 0.1], index=1)
        effect = right.slider("Minimum absolute log₂ fold change", 0.0, 4.0, 1.0, 0.25)
        fold = frame.log2FoldChange
        keep = (frame.padj < threshold) & (fold.abs() >= effect)
        frame["Direction"] = np.select(
            [keep & (fold > 0), keep & (fold < 0)], ["Higher", "Lower"], default="Other"
        )
        frame["−log₁₀ adjusted P"] = -np.log10(frame.padj.clip(lower=1e-300))
        st.caption(
            f"{keep.sum():,} genes meet both cutoffs across ten paired donors. Hover over a point to read the gene name."
        )
        fig = px.scatter(
            frame.iloc[::-1],
            x="log2FoldChange",
            y="−log₁₀ adjusted P",
            color="Direction",
            hover_name="gene",
            labels={"log2FoldChange": "Tumor versus non-tumor log₂ fold change"},
            color_discrete_map={"Other": "#BBCAD6", "Higher": COLORS[1], "Lower": COLORS[0]},
        )
        plot(fig.update_traces(marker_size=5, marker_opacity=0.75))
        return frame[keep]
    if name == "Variant interpretation":
        views = {
            "NA12878 · chromosome 22": ("sample", "status"),
            "BRCA1 · coding panel": ("brca1_panel", "tier"),
            "BRCA1 · frequency review": ("evidence", "evidence"),
        }
        choice = st.selectbox("Select an independent analysis", list(views))
        filename, field = views[choice]
        if filename == "sample":
            st.caption(
                "No sample allele reached a pathogenic or likely pathogenic teaching tier. "
                "Two rare calls lie in duplicated regions. Inspect the reasons for withheld evidence."
            )
        else:
            st.caption(
                "These chromosome 17 records are separate from NA12878. "
                "Compare archive labels with the teaching rules. No diagnostic use."
            )
        frame = choose(read(filename), field, "Show groups")
        counts = frame.groupby(field).size().rename("Alleles").reset_index()
        plot(
            px.bar(
                counts,
                y=field,
                x="Alleles",
                orientation="h",
                color_discrete_sequence=COLORS,
                labels={field: "Review group"},
            )
        )
        return frame
    if name == "Variant calling":
        frame = choose(read("calls"), "kind", "Allele types")
        st.caption(
            "An allele outside the GIAB subset may still be genuine. This comparison has no callable-region mask."
        )
        plot(
            px.scatter(
                frame,
                x="pos",
                y="depth",
                color="in_giab",
                hover_data=["ref", "alt", "quality", "effect"],
                labels={
                    "pos": "Chromosome 22 position",
                    "depth": "Read depth",
                    "in_giab": "GIAB match",
                },
                color_discrete_sequence=COLORS,
            )
        )
        return frame
    if name == "Single-cell atlas":
        frame = choose(read("cells"), "cell_type", "Inspect cell populations")
        st.caption(
            "Distances are shown in two dimensions. Annotations come from marker combinations in one blood sample."
        )
        plot(
            px.scatter(
                frame,
                x="umap_1",
                y="umap_2",
                color="cell_type",
                hover_data=["barcode", "cluster", "total_counts"],
                labels={"umap_1": "UMAP 1", "umap_2": "UMAP 2"},
                color_discrete_sequence=COLORS,
            )
        )
        return frame
    if name == "Parkinson’s classifier":
        st.caption(
            "Published test split, 30 cases and 40 controls. Error bars show 95% participant bootstrap intervals for fixed models."
        )
        frame = read("auc_intervals")
        fig = px.scatter(
            frame,
            x="auc",
            y="model",
            error_x=frame.upper_95 - frame.auc,
            error_x_minus=frame.auc - frame.lower_95,
            labels={"auc": "Test ROC AUC", "model": "Model"},
            range_x=[0.35, 1],
            color_discrete_sequence=COLORS,
        )
        fig.add_vline(x=0.5, line_dash="dot")
        plot(fig.update_traces(marker_size=13))
        return read("test")
    st.caption(
        "Lower scores rank first. The missing middle range of measured activity reflects the assay selection criteria."
    )
    frame = choose(read("screen"), "group", "Compound groups")
    plot(
        px.scatter(
            frame,
            x="score",
            y="ic50_nm",
            color="group",
            hover_name="id",
            hover_data=["rotatable", "mw", "logp"],
            log_y=True,
            labels={"score": "Vina score (kcal/mol)", "ic50_nm": "Measured IC₅₀ (nM)"},
            color_discrete_sequence=COLORS,
        )
    )
    with st.expander("Inspect the ten leading poses from the full screen"):
        st.image(str(folder / "figures/poses.png"))
    return frame


def main():
    st.set_page_config(page_title="Sabiha Patan · Results", layout="wide")
    st.sidebar.title("Sabiha Patan")
    st.sidebar.caption("M.Sc. Medical Bioinformatics")
    name = st.sidebar.radio("Choose a study", list(STUDIES))
    st.sidebar.caption(
        "All six views read local results. Controls change this view without refitting models or editing files."
    )
    st.title(name)
    table = render(ROOT / STUDIES[name] / "results", name)
    st.subheader(f"Results · {len(table):,} rows")
    st.dataframe(table, hide_index=True, height=310)
    st.download_button(
        "Download visible rows",
        table.to_csv(index=False),
        file_name=f"{Path(STUDIES[name]).name}.csv",
        mime="text/csv",
    )


if __name__ == "__main__":
    main()
