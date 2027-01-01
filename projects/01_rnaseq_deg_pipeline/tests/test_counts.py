from importlib import import_module
from pathlib import Path
import pytest

read_geo = import_module("projects.01_rnaseq_deg_pipeline.src.inputs").read_geo
quality = import_module("projects.01_rnaseq_deg_pipeline.src.differential").quality
hits = import_module("projects.01_rnaseq_deg_pipeline.src.differential").hits
fit = import_module("projects.01_rnaseq_deg_pipeline.src.differential").fit
paired_values = import_module("projects.01_rnaseq_deg_pipeline.src.differential").paired_values

FIX = Path(__file__).parent / "fixtures"


def example():
    return read_geo(FIX / "counts.tsv.gz", FIX / "meta.tsv.gz")


def test_paired_alignment():
    counts, meta = example()
    assert counts.index.equals(meta.index)
    assert counts.loc["101C", "A1BG"] == 64
    assert counts.loc["29N", "A1BG"] == 87
    assert "1-Mar" not in counts
    assert meta.loc["29N", "condition"] == "Nontumor"
    assert meta.donor.nunique() == 10
    assert meta.groupby("donor").condition.nunique().eq(2).all()
    with pytest.raises(ValueError, match="Misaligned"):
        fit(counts, meta.iloc[::-1], "Cancer", "Nontumor")


def test_count_validation():
    counts, _ = example()
    qc = quality(counts)
    assert qc.library.eq(counts.sum(axis=1)).all()
    assert qc.detected.between(0, 1).all()
    with pytest.raises(ValueError, match="integer"):
        quality(counts.div(counts.sum(axis=1), axis=0))


def test_reported_hits():
    import pandas as pd

    table = pd.read_csv(FIX / "effects.csv", index_col="gene")
    answer = hits(table)
    assert 0 < len(answer) < len(table)
    assert answer.padj.max() < 0.05
    assert answer.log2FoldChange.abs().min() >= 1


def test_pairing_uses_donor_ids_instead_of_row_positions():
    counts, meta = example()
    order = meta.sort_values("condition").index
    pairs = paired_values(counts.loc[order], meta.loc[order], ["A1BG", "A1CF"])
    by_gene = pairs.set_index(["gene", "donor"])
    assert len(by_gene) == 20
    assert by_gene.loc[("A1BG", "29")].to_list() == [87, 169]
    assert by_gene.loc[("A1CF", "101")].to_list() == [3111, 255]
    with pytest.raises(ValueError, match="matched measurement"):
        paired_values(counts.drop("29C"), meta.drop("29C"), ["A1BG"])
