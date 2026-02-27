"""
84. Plot Expression Trends (Text-Based Visualization)

Problem:
    Visualize gene expression patterns across samples or conditions using
    text-based plots. This is useful for quick inspection without requiring
    matplotlib or any external plotting library.

Biological Context:
    Visual inspection of expression data helps identify:
    - Genes that are consistently up/down across conditions
    - Outlier samples with unexpected expression patterns
    - Expression trends across a time course
    - The distribution of expression values
    Text-based plots provide quick insights directly in the terminal.
"""

import statistics
from typing import Dict, List, Optional


def bar_chart_horizontal(values: Dict[str, float],
                         title: str = "",
                         width: int = 50,
                         char: str = "#") -> None:
    """
    Print a horizontal bar chart.

    Args:
        values: Label -> value mapping.
        title: Chart title.
        width: Maximum bar width in characters.
        char: Character to use for bars.
    """
    if title:
        print(f"\n  {title}")
        print(f"  {'=' * len(title)}")

    max_val = max(values.values()) if values else 1
    max_label = max(len(k) for k in values) if values else 0

    for label, val in values.items():
        bar_len = int(val / max_val * width) if max_val > 0 else 0
        bar = char * bar_len
        print(f"  {label:>{max_label}} | {bar} {val:.1f}")


def grouped_bar_chart(data: Dict[str, Dict[str, float]],
                      title: str = "",
                      width: int = 40) -> None:
    """
    Print a grouped horizontal bar chart (multiple conditions per gene).

    Args:
        data: Gene -> {condition: value} dict.
        title: Chart title.
        width: Maximum bar width.
    """
    if title:
        print(f"\n  {title}")
        print(f"  {'=' * len(title)}")

    # Find global max for scaling
    all_vals = [v for cond_vals in data.values() for v in cond_vals.values()]
    max_val = max(all_vals) if all_vals else 1

    conditions = list(next(iter(data.values())).keys()) if data else []
    chars = ["#", "=", "~", "+", "*"]

    # Legend
    legend_parts = [f"{chars[i % len(chars)]} = {c}" for i, c in enumerate(conditions)]
    print(f"  Legend: {', '.join(legend_parts)}\n")

    max_label = max(len(k) for k in data) if data else 0

    for gene, cond_vals in data.items():
        for i, (cond, val) in enumerate(cond_vals.items()):
            bar_len = int(val / max_val * width) if max_val > 0 else 0
            bar = chars[i % len(chars)] * bar_len
            label = gene if i == 0 else ""
            print(f"  {label:>{max_label}} | {bar} {val:.1f}")
        print(f"  {'':>{max_label}} |")


def sparkline(values: List[float], width: int = 1) -> str:
    """Create a sparkline string from a list of values."""
    blocks = " _.,:-=!#"
    if not values:
        return ""
    min_v = min(values)
    max_v = max(values)
    rng = max_v - min_v if max_v != min_v else 1

    result = ""
    for v in values:
        idx = int((v - min_v) / rng * (len(blocks) - 1))
        result += blocks[idx] * width
    return result


def histogram_text(values: List[float],
                   bins: int = 10,
                   title: str = "",
                   width: int = 40) -> None:
    """
    Print a text-based histogram.

    Args:
        values: List of numeric values.
        bins: Number of bins.
        title: Chart title.
        width: Maximum bar width.
    """
    if title:
        print(f"\n  {title}")
        print(f"  {'=' * len(title)}")

    min_v = min(values)
    max_v = max(values)
    bin_width = (max_v - min_v) / bins if max_v != min_v else 1

    # Count values per bin
    bin_counts = [0] * bins
    for v in values:
        idx = min(int((v - min_v) / bin_width), bins - 1)
        bin_counts[idx] += 1

    max_count = max(bin_counts) if bin_counts else 1

    for i in range(bins):
        lo = min_v + i * bin_width
        hi = lo + bin_width
        bar_len = int(bin_counts[i] / max_count * width)
        bar = "#" * bar_len
        print(f"  [{lo:>6.1f} - {hi:>6.1f}) |{bar} ({bin_counts[i]})")


def expression_heatmap_text(expression: Dict[str, Dict[str, float]],
                            genes: List[str],
                            samples: List[str],
                            title: str = "") -> None:
    """
    Print a text-based heatmap of expression values using unicode blocks.

    Low expression = space/dot, high expression = filled block.
    """
    blocks = " .:-=+*#@"

    if title:
        print(f"\n  {title}")
        print(f"  {'=' * len(title)}")

    # Find global min/max for scaling
    all_vals = [expression[g][s] for g in genes for s in samples]
    min_v = min(all_vals)
    max_v = max(all_vals)
    rng = max_v - min_v if max_v != min_v else 1

    # Header
    max_gene = max(len(g) for g in genes)
    print(f"  {'':>{max_gene}}  ", end="")
    for s in samples:
        print(f"{s[:6]:>7}", end="")
    print("   Low [ .:-=+*#@] High")

    print(f"  {'':>{max_gene}}  " + "-" * (7 * len(samples)))

    for gene in genes:
        print(f"  {gene:>{max_gene}} |", end="")
        for s in samples:
            val = expression[gene][s]
            idx = min(int((val - min_v) / rng * (len(blocks) - 1)), len(blocks) - 1)
            # Use 3 chars per cell for visibility
            cell = f"  {blocks[idx] * 3}  "
            print(cell[:7], end="")
        print()


def line_plot_text(data: Dict[str, List[float]],
                   x_labels: List[str],
                   title: str = "",
                   height: int = 15,
                   width_per_point: int = 8) -> None:
    """
    Print a simple text-based line plot showing trends.

    Args:
        data: Series name -> list of y-values.
        x_labels: Labels for x-axis points.
        title: Chart title.
        height: Plot height in rows.
        width_per_point: Characters per x-axis point.
    """
    if title:
        print(f"\n  {title}")
        print(f"  {'=' * len(title)}")

    all_vals = [v for series in data.values() for v in series]
    min_v = min(all_vals)
    max_v = max(all_vals)
    rng = max_v - min_v if max_v != min_v else 1

    n_points = len(x_labels)
    plot_width = n_points * width_per_point

    # Markers for different series
    markers = "o*+xDsv"

    # Build the plot grid
    grid = [[" " for _ in range(plot_width)] for _ in range(height)]

    series_list = list(data.items())
    for si, (name, values) in enumerate(series_list):
        marker = markers[si % len(markers)]
        for i, v in enumerate(values):
            row = height - 1 - int((v - min_v) / rng * (height - 1))
            col = i * width_per_point + width_per_point // 2
            if 0 <= row < height and 0 <= col < plot_width:
                grid[row][col] = marker

    # Print with y-axis
    for r in range(height):
        y_val = max_v - r * rng / (height - 1)
        print(f"  {y_val:>7.1f} |", end="")
        print("".join(grid[r]))

    # X-axis
    print(f"  {'':>7} +{''.join('-' * plot_width)}")
    print(f"  {'':>8} ", end="")
    for label in x_labels:
        print(f"{label:^{width_per_point}}", end="")
    print()

    # Legend
    print(f"\n  Legend: ", end="")
    for si, (name, _) in enumerate(series_list):
        print(f"{markers[si % len(markers)]}={name}  ", end="")
    print()


if __name__ == "__main__":
    print("=== Text-Based Expression Visualization ===")

    # Sample data
    samples = ["Ctrl_1", "Ctrl_2", "Drug_1", "Drug_2", "Drug_3"]
    expression = {
        "TP53":   {"Ctrl_1": 40, "Ctrl_2": 42, "Drug_1": 85, "Drug_2": 88, "Drug_3": 82},
        "EGFR":   {"Ctrl_1": 22, "Ctrl_2": 20, "Drug_1": 18, "Drug_2": 15, "Drug_3": 20},
        "MYC":    {"Ctrl_1": 50, "Ctrl_2": 48, "Drug_1": 22, "Drug_2": 20, "Drug_3": 25},
        "PTEN":   {"Ctrl_1": 30, "Ctrl_2": 32, "Drug_1": 55, "Drug_2": 58, "Drug_3": 52},
        "CDKN1A": {"Ctrl_1": 15, "Ctrl_2": 18, "Drug_1": 72, "Drug_2": 75, "Drug_3": 68},
        "BCL2":   {"Ctrl_1": 35, "Ctrl_2": 38, "Drug_1": 10, "Drug_2": 12, "Drug_3": 8},
        "GAPDH":  {"Ctrl_1": 100,"Ctrl_2": 98, "Drug_1": 99, "Drug_2": 101,"Drug_3": 100},
    }

    # 1. Bar chart of mean expression per gene
    gene_means = {g: statistics.mean(expression[g][s] for s in samples)
                  for g in expression}
    bar_chart_horizontal(gene_means, "Mean Expression Per Gene")

    # 2. Grouped bar chart: Control vs Drug
    grouped = {}
    for gene in ["TP53", "MYC", "PTEN", "CDKN1A", "BCL2"]:
        ctrl_mean = statistics.mean(expression[gene][s] for s in ["Ctrl_1", "Ctrl_2"])
        drug_mean = statistics.mean(expression[gene][s] for s in ["Drug_1", "Drug_2", "Drug_3"])
        grouped[gene] = {"Control": ctrl_mean, "Drug": drug_mean}

    grouped_bar_chart(grouped, "Control vs Drug Expression")

    # 3. Histogram of all expression values
    all_values = [expression[g][s] for g in expression for s in samples]
    histogram_text(all_values, bins=8, title="Distribution of All Expression Values")

    # 4. Heatmap
    genes = list(expression.keys())
    expression_heatmap_text(expression, genes, samples, "Expression Heatmap")

    # 5. Sparklines per gene
    print("\n  Gene Expression Sparklines")
    print(f"  {'=' * 28}")
    for gene in expression:
        vals = [expression[gene][s] for s in samples]
        spark = sparkline(vals, width=2)
        print(f"  {gene:<8} [{spark}] {min(vals):.0f}-{max(vals):.0f}")

    # 6. Time-course line plot
    time_data = {
        "TP53":  [40, 55, 70, 82, 85],
        "MYC":   [50, 42, 35, 25, 20],
        "GAPDH": [100, 99, 101, 100, 98],
    }
    time_labels = ["0h", "6h", "12h", "24h", "48h"]
    line_plot_text(time_data, time_labels,
                   title="Gene Expression Time Course (Drug Treatment)")
