"""Turn the Nextflow DAG, MultiQC exports and normalised VCFs into compact results."""

import ast
from io import BytesIO
from pathlib import Path
import re
import subprocess

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image

from portfolio import BLUE, CORAL, NAVY, TEAL, save, style
from .variants import compare, export_sites, read_calls, spectrum


def draw_workflow(dot_file, destination):
    """Keep real process dependencies, omitting file endpoints from Nextflow's DOT."""
    source = dot_file.read_text()
    labels = dict(re.findall(r'(v\d+) \[label="([A-Z_]+)"\]', source))
    links = {
        (labels[a], labels[b])
        for a, b in re.findall(r"(v\d+) -> (v\d+)", source)
        if a in labels and b in labels
    }
    if not links:
        raise ValueError("Expected process edges in the Nextflow graph")
    lines = [
        "digraph pipeline {",
        "graph [rankdir=LR, pad=0.2, ranksep=0.5, nodesep=0.36, dpi=150];",
        f'node [shape=box, style="rounded,filled", color="{NAVY}", fillcolor="{NAVY}", '
        'fontname="Helvetica-Bold", fontsize=12, margin="0.16,0.12", fontcolor=white];',
        'edge [color="#65839C", penwidth=1.6, arrowsize=0.7];',
    ]
    for node in sorted(labels.values()):
        label = node.replace("_", " ").title()
        label = {"FASTQC": "FastQC", "MULTIQC": "MultiQC", "ANNOTATE": "SnpEff"}.get(node, label)
        colour = TEAL if node in {"MULTIQC", "ANNOTATE"} else NAVY
        lines.append(f'{node} [label="{label}", fillcolor="{colour}", color="{colour}"];')
    lines.extend(f"{a} -> {b};" for a, b in sorted(links))
    lines.append("}")
    png = subprocess.check_output(["dot", "-Tpng"], input="\n".join(lines).encode())
    with Image.open(BytesIO(png)) as image:
        image.save(destination, dpi=(150, 150))


def qc_summary(folder):
    """Use read counts from the module exports, before MultiQC scales to millions."""
    reads = pd.read_table(folder / "multiqc_fastp.txt", usecols=["summary"])
    fastp = ast.literal_eval(reads.summary.iloc[0])
    aln = pd.read_table(folder / "multiqc_samtools_stats.txt").iloc[0]
    retained = fastp["after_filtering"]["total_reads"]
    if retained != aln.raw_total_sequences:
        raise ValueError("fastp output and aligned read counts disagree")
    return pd.Series(
        {
            "Recovered": fastp["before_filtering"]["total_reads"],
            "After fastp": retained,
            "Mapped": aln.reads_mapped,
            "Proper pairs": aln.reads_properly_paired,
        },
        dtype=int,
        name="reads",
    )


def plot_quality(folder, counts, path):
    exported = pd.read_table(folder / "fastqc_per_base_sequence_quality_plot.txt", index_col=0)
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4), width_ratios=(1.4, 1))
    for (sample, row), color in zip(exported.iterrows(), [TEAL, BLUE], strict=True):
        cycle, quality = zip(*(ast.literal_eval(point) for point in row.dropna()))
        left.plot(cycle, quality, label=sample.split("_")[-1], color=color, lw=1.8)
    left.set(xlabel="Read position (bp)", ylabel="Mean Phred quality")
    left.set_title("FastQC across 150 cycles")
    left.legend(ncols=2)
    bars = right.barh(counts.index, counts.values, color=[NAVY, BLUE, TEAL, TEAL])
    right.bar_label(bars, fmt="{:,.0f}", color="white", padding=-45, weight="bold")
    right.set(xlabel="Individual reads", xlim=(0, counts.max() * 1.02))
    right.invert_yaxis()
    right.set_title("MultiQC read counts")
    save(fig, path)


def plot_calls(calls, truth, path):
    fig, (top, bottom) = plt.subplots(2, 1, figsize=(9.3, 5.7), height_ratios=(1.7, 1))
    shared = calls.index.isin(truth.index)
    for label, mask, color in [("Also in GIAB", shared, TEAL), ("Call set only", ~shared, CORAL)]:
        top.scatter(
            calls.index.get_level_values("pos")[mask] / 1e6,
            calls.depth[mask].astype(int),
            color=color,
            s=35,
            label=label,
            alpha=0.86,
        )
    top.set(xlabel="GRCh38 chromosome 22 position (Mb)", ylabel="Sample depth")
    top.set_title("Where do the filtered calls agree with GIAB?")
    top.legend(loc="upper left", ncols=2)
    top.set_ylim(0, max(calls.depth.astype(int)) * 1.3)
    labels = ["SNV", "Insertion", "Deletion"]
    for i, (frame, color, name) in enumerate([(calls, TEAL, "Filtered"), (truth, NAVY, "GIAB")]):
        types = frame.kind.replace({"Transition": "SNV", "Transversion": "SNV"})
        nums = types.value_counts().reindex(labels, fill_value=0)
        bars = bottom.barh(
            np.arange(len(labels)) + (i - 0.5) * 0.38, nums, 0.34, color=color, label=name
        )
        bottom.bar_label(bars, padding=4)
    bottom.set_yticks(np.arange(len(labels)), labels)
    bottom.invert_yaxis()
    bottom.set_xlabel("Alternate alleles")
    bottom.margins(x=0.12)
    bottom.legend(loc="lower right", ncols=2)
    save(fig, path)


def plot_substitutions(summary, path):
    fig, ax = plt.subplots(figsize=(8, 3.7))
    ax.barh(summary.index, summary.transitions, color=TEAL, label="Transitions")
    ax.barh(
        summary.index,
        summary.transversions,
        left=summary.transitions,
        color=BLUE,
        label="Transversions",
    )
    for container in ax.containers:
        ax.bar_label(container, color="white", label_type="center", weight="bold")
    for name, row in summary.iterrows():
        ax.text(row.transitions + row.transversions + 2, name, f"{row.ti_tv:.2f}", va="center")
    ax.set_xlim(0, (summary.transitions + summary.transversions).max() * 1.17)
    ax.set_title("Transition / transversion ratio by call set")
    ax.invert_yaxis()
    ax.set_xlabel("Single-nucleotide substitutions")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.23), ncols=2)
    save(fig, path)


def report(results):
    style()
    runtime = results
    tables, figures = results / "tables", results / "figures"
    for directory in (tables, figures):
        directory.mkdir(parents=True, exist_ok=True)
    raw, passed, truth = (
        read_calls(runtime / f"{name}.vcf") for name in ("candidates", "annotated", "giab")
    )
    if not passed.effect.all() or not passed.index.isin(raw.index).all():
        raise ValueError("Expected annotated calls to be a subset of the candidates")
    passed["in_giab"] = passed.index.isin(truth.index)
    passed.to_csv(tables / "calls.csv")
    export_sites(runtime / "annotated.vcf", tables / "teaching_sites.vcf")
    comparisons = pd.DataFrame(
        [compare(x, truth) for x in (raw, passed)], index=["Before filters", "After filters"]
    )
    comparisons.to_csv(tables / "comparison.csv", index_label="stage")
    print(comparisons)
    sets = {"Before filters": raw, "After filters": passed, "GIAB": truth}
    summary = pd.DataFrame.from_dict(
        {key: spectrum(x) for key, x in sets.items()},
        orient="index",
        columns=["transitions", "transversions", "ti_tv"],
    )
    summary.to_csv(tables / "substitutions.csv", index_label="stage")
    qc = runtime / "multiqc_data"
    counts = qc_summary(qc)
    counts.to_csv(tables / "reads.csv", index_label="stage")
    plot_quality(qc, counts, figures / "multiqc.png")
    plot_calls(passed, truth, figures / "calls.png")
    plot_substitutions(summary, figures / "titv.png")
    draw_workflow(runtime / "workflow.dot", figures / "workflow.png")


if __name__ == "__main__":
    report(Path.cwd())
