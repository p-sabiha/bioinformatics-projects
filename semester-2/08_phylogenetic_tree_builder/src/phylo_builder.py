#!/usr/bin/env python3
"""
Phylogenetic Tree Builder
=========================
Reads multiple aligned sequences in FASTA format, computes a pairwise distance
matrix (p-distance), builds phylogenetic trees using both UPGMA and Neighbor-Joining
algorithms, and outputs trees in Newick format with ASCII visualization.
"""

import argparse
import os
import sys
from dataclasses import dataclass, field
from typing import Optional, Union


# ---------------------------------------------------------------------------
# Data structures
# ---------------------------------------------------------------------------

@dataclass
class Sequence:
    """A named biological sequence."""
    name: str
    sequence: str

    @property
    def length(self) -> int:
        return len(self.sequence)


@dataclass
class TreeNode:
    """A node in a phylogenetic tree (leaf or internal)."""
    name: str
    left: Optional["TreeNode"] = None
    right: Optional["TreeNode"] = None
    branch_length: float = 0.0
    # For NJ with 3-way final join
    center: Optional["TreeNode"] = None

    @property
    def is_leaf(self) -> bool:
        return self.left is None and self.right is None


# ---------------------------------------------------------------------------
# FASTA parsing
# ---------------------------------------------------------------------------

def parse_fasta(filepath: str) -> list[Sequence]:
    """Parse a FASTA file and return a list of Sequence objects.

    Args:
        filepath: Path to the FASTA file.

    Returns:
        List of Sequence objects.
    """
    sequences: list[Sequence] = []
    current_name: Optional[str] = None
    current_seq_parts: list[str] = []

    with open(filepath, "r") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                # Save previous sequence
                if current_name is not None:
                    sequences.append(Sequence(
                        name=current_name,
                        sequence="".join(current_seq_parts).upper(),
                    ))
                # Start a new sequence -- use first word as the name
                current_name = line[1:].split()[0]
                current_seq_parts = []
            else:
                current_seq_parts.append(line)

    # Don't forget the last sequence
    if current_name is not None:
        sequences.append(Sequence(
            name=current_name,
            sequence="".join(current_seq_parts).upper(),
        ))

    return sequences


# ---------------------------------------------------------------------------
# Distance matrix computation
# ---------------------------------------------------------------------------

def p_distance(seq_a: str, seq_b: str) -> float:
    """Compute p-distance between two aligned sequences.

    p-distance = (number of mismatches) / (number of comparable positions)

    Positions where either sequence has a gap ('-') are excluded.

    Args:
        seq_a: First aligned sequence string.
        seq_b: Second aligned sequence string.

    Returns:
        The p-distance as a float between 0 and 1.
    """
    comparable = 0
    mismatches = 0

    min_len = min(len(seq_a), len(seq_b))
    for i in range(min_len):
        a = seq_a[i]
        b = seq_b[i]
        if a == "-" or b == "-":
            continue
        comparable += 1
        if a != b:
            mismatches += 1

    if comparable == 0:
        return 1.0  # No comparable positions => maximum distance

    return mismatches / comparable


def compute_distance_matrix(sequences: list[Sequence]) -> tuple[list[str], list[list[float]]]:
    """Compute a pairwise p-distance matrix for all sequences.

    Args:
        sequences: List of Sequence objects.

    Returns:
        Tuple of (list of names, 2D distance matrix).
    """
    n = len(sequences)
    names = [s.name for s in sequences]
    matrix = [[0.0] * n for _ in range(n)]

    for i in range(n):
        for j in range(i + 1, n):
            dist = p_distance(sequences[i].sequence, sequences[j].sequence)
            matrix[i][j] = dist
            matrix[j][i] = dist

    return names, matrix


def format_distance_matrix(names: list[str], matrix: list[list[float]]) -> str:
    """Format the distance matrix as a readable string.

    Args:
        names: Sequence names.
        matrix: 2D distance matrix.

    Returns:
        Formatted string representation.
    """
    n = len(names)
    # Determine column width
    max_name_len = max(len(name) for name in names)
    col_width = max(max_name_len, 8)

    lines: list[str] = []

    # Header row
    header = " " * (col_width + 2) + "  ".join(name.rjust(col_width) for name in names)
    lines.append(header)

    # Data rows
    for i in range(n):
        row_vals = "  ".join(f"{matrix[i][j]:.4f}".rjust(col_width) for j in range(n))
        lines.append(f"{names[i].ljust(col_width)}  {row_vals}")

    return "\n".join(lines)


# ---------------------------------------------------------------------------
# UPGMA algorithm
# ---------------------------------------------------------------------------

def build_upgma(names: list[str], dist_matrix: list[list[float]]) -> TreeNode:
    """Build a phylogenetic tree using the UPGMA algorithm.

    UPGMA (Unweighted Pair Group Method with Arithmetic Mean) is a hierarchical
    clustering method that assumes a constant rate of evolution (molecular clock).

    Args:
        names: Sequence names.
        dist_matrix: Pairwise distance matrix.

    Returns:
        Root TreeNode of the UPGMA tree.
    """
    n = len(names)

    # Deep copy the distance matrix
    D = [row[:] for row in dist_matrix]

    # Initialize clusters: each taxon is its own cluster
    clusters: list[Optional[TreeNode]] = [TreeNode(name=name) for name in names]
    cluster_sizes: list[int] = [1] * n
    # Heights track the height (distance from tips) for each cluster
    heights: list[float] = [0.0] * n
    active: list[bool] = [True] * n

    for _step in range(n - 1):
        # Find the pair of active clusters with the smallest distance
        min_dist = float("inf")
        min_i, min_j = -1, -1

        for i in range(n):
            if not active[i]:
                continue
            for j in range(i + 1, n):
                if not active[j]:
                    continue
                if D[i][j] < min_dist:
                    min_dist = D[i][j]
                    min_i, min_j = i, j

        # New node height is half the distance
        new_height = min_dist / 2.0

        # Create new internal node
        left_node = clusters[min_i]
        right_node = clusters[min_j]

        # Branch lengths from new node to children
        assert left_node is not None
        assert right_node is not None
        left_node.branch_length = new_height - heights[min_i]
        right_node.branch_length = new_height - heights[min_j]

        new_node = TreeNode(
            name=f"({left_node.name},{right_node.name})",
            left=left_node,
            right=right_node,
        )

        # Update: replace cluster i with the merged cluster, deactivate j
        size_i = cluster_sizes[min_i]
        size_j = cluster_sizes[min_j]
        new_size = size_i + size_j

        # Update distances using the weighted average (UPGMA formula)
        for k in range(n):
            if not active[k] or k == min_i or k == min_j:
                continue
            new_dist = (D[min_i][k] * size_i + D[min_j][k] * size_j) / new_size
            D[min_i][k] = new_dist
            D[k][min_i] = new_dist

        clusters[min_i] = new_node
        cluster_sizes[min_i] = new_size
        heights[min_i] = new_height
        active[min_j] = False

    # Find the remaining active cluster (the root)
    for i in range(n):
        if active[i]:
            root = clusters[i]
            assert root is not None
            return root

    # Should not reach here
    raise RuntimeError("UPGMA failed to produce a tree.")


# ---------------------------------------------------------------------------
# Neighbor-Joining algorithm
# ---------------------------------------------------------------------------

def build_neighbor_joining(names: list[str], dist_matrix: list[list[float]]) -> TreeNode:
    """Build a phylogenetic tree using the Neighbor-Joining algorithm.

    NJ does not assume a molecular clock. It produces an unrooted tree, which we
    represent by selecting an arbitrary root.

    Args:
        names: Sequence names.
        dist_matrix: Pairwise distance matrix.

    Returns:
        Root TreeNode of the NJ tree.
    """
    n = len(names)

    # Working copy of distances -- use a dict for flexible indexing
    D: dict[tuple[int, int], float] = {}
    for i in range(n):
        for j in range(n):
            D[(i, j)] = dist_matrix[i][j]

    # Active nodes
    nodes: dict[int, TreeNode] = {i: TreeNode(name=names[i]) for i in range(n)}
    active: set[int] = set(range(n))
    next_id = n  # ID for next internal node

    while len(active) > 3:
        active_list = sorted(active)
        num_active = len(active_list)

        # Step 1: Compute net divergence r(i) for each active node
        r: dict[int, float] = {}
        for i in active_list:
            r[i] = sum(D[(i, j)] for j in active_list if j != i)

        # Step 2: Find the pair (i, j) minimizing Q(i,j) = (n-2)*D(i,j) - r(i) - r(j)
        min_q = float("inf")
        min_i, min_j = -1, -1

        for idx_a in range(num_active):
            i = active_list[idx_a]
            for idx_b in range(idx_a + 1, num_active):
                j = active_list[idx_b]
                q_val = (num_active - 2) * D[(i, j)] - r[i] - r[j]
                if q_val < min_q:
                    min_q = q_val
                    min_i, min_j = i, j

        # Step 3: Compute branch lengths to the new node
        dist_ij = D[(min_i, min_j)]
        branch_i = 0.5 * dist_ij + (r[min_i] - r[min_j]) / (2.0 * (num_active - 2))
        branch_j = dist_ij - branch_i

        # Ensure non-negative branch lengths
        branch_i = max(branch_i, 0.0)
        branch_j = max(branch_j, 0.0)

        # Step 4: Create a new internal node
        node_i = nodes[min_i]
        node_j = nodes[min_j]
        node_i.branch_length = branch_i
        node_j.branch_length = branch_j

        new_node = TreeNode(
            name=f"Internal_{next_id}",
            left=node_i,
            right=node_j,
        )

        # Step 5: Compute distances from the new node to all other active nodes
        new_id = next_id
        next_id += 1

        for k in active_list:
            if k == min_i or k == min_j:
                continue
            d_new_k = 0.5 * (D[(min_i, k)] + D[(min_j, k)] - dist_ij)
            D[(new_id, k)] = d_new_k
            D[(k, new_id)] = d_new_k

        D[(new_id, new_id)] = 0.0

        # Update active set
        active.remove(min_i)
        active.remove(min_j)
        active.add(new_id)
        nodes[new_id] = new_node

    # Final step: connect the last 3 nodes
    remaining = sorted(active)
    a, b, c = remaining[0], remaining[1], remaining[2]

    # Compute branch lengths for the 3-way join
    d_ab = D[(a, b)]
    d_ac = D[(a, c)]
    d_bc = D[(b, c)]

    branch_a = 0.5 * (d_ab + d_ac - d_bc)
    branch_b = 0.5 * (d_ab + d_bc - d_ac)
    branch_c = 0.5 * (d_ac + d_bc - d_ab)

    branch_a = max(branch_a, 0.0)
    branch_b = max(branch_b, 0.0)
    branch_c = max(branch_c, 0.0)

    node_a = nodes[a]
    node_b = nodes[b]
    node_c = nodes[c]
    node_a.branch_length = branch_a
    node_b.branch_length = branch_b
    node_c.branch_length = branch_c

    # Create root as a trifurcation -- we model it as ((a,b),c)
    internal = TreeNode(
        name="Internal_root_left",
        left=node_a,
        right=node_b,
    )
    internal.branch_length = 0.0

    root = TreeNode(
        name="Root",
        left=internal,
        right=node_c,
    )

    return root


# ---------------------------------------------------------------------------
# Newick format output
# ---------------------------------------------------------------------------

def to_newick(node: TreeNode) -> str:
    """Convert a tree to Newick format string.

    Args:
        node: Root node of the tree.

    Returns:
        Newick format string.
    """
    def _recurse(n: TreeNode) -> str:
        if n.is_leaf:
            return f"{n.name}:{n.branch_length:.4f}"
        parts: list[str] = []
        if n.left is not None:
            parts.append(_recurse(n.left))
        if n.right is not None:
            parts.append(_recurse(n.right))
        if n.center is not None:
            parts.append(_recurse(n.center))
        inner = ",".join(parts)
        if n.branch_length > 0:
            return f"({inner}):{n.branch_length:.4f}"
        return f"({inner})"

    return _recurse(node) + ";"


# ---------------------------------------------------------------------------
# ASCII tree visualization
# ---------------------------------------------------------------------------

def tree_to_ascii(node: TreeNode, prefix: str = "", is_left: bool = True,
                  is_root: bool = True) -> str:
    """Generate an ASCII art representation of the tree.

    Args:
        node: Current TreeNode.
        prefix: Current indentation prefix.
        is_left: Whether this node is a left child.
        is_root: Whether this is the root call.

    Returns:
        ASCII art string.
    """
    lines: list[str] = []

    if node.is_leaf:
        if is_root:
            connector = ""
        elif is_left:
            connector = prefix + "├── "
        else:
            connector = prefix + "└── "
        bl_str = f" ({node.branch_length:.4f})" if node.branch_length > 0 else ""
        lines.append(f"{connector}{node.name}{bl_str}")
    else:
        # Recursively draw children
        children: list[TreeNode] = []
        if node.left is not None:
            children.append(node.left)
        if node.right is not None:
            children.append(node.right)
        if node.center is not None:
            children.append(node.center)

        for idx, child in enumerate(children):
            is_last = (idx == len(children) - 1)

            if is_root:
                child_prefix = prefix
                child_connector = ""
            elif is_left:
                child_prefix = prefix + "│   "
            else:
                child_prefix = prefix + "    "

            if is_root:
                child_lines = tree_to_ascii(child, prefix=child_prefix,
                                            is_left=(not is_last), is_root=False)
            else:
                child_lines = tree_to_ascii(child, prefix=child_prefix if not is_root else prefix,
                                            is_left=(not is_last), is_root=False)
            lines.append(child_lines)

    return "\n".join(lines)


def simple_ascii_tree(node: TreeNode, indent: int = 0) -> str:
    """A simpler ASCII tree renderer using indentation and lines.

    Args:
        node: Root TreeNode.
        indent: Current indentation level.

    Returns:
        ASCII art string.
    """
    lines: list[str] = []
    prefix = "    " * indent

    if node.is_leaf:
        bl_str = f"  [{node.branch_length:.4f}]"
        lines.append(f"{prefix}── {node.name}{bl_str}")
    else:
        bl_str = f"  [{node.branch_length:.4f}]" if node.branch_length > 0 else ""
        lines.append(f"{prefix}┬{bl_str}")

        children: list[TreeNode] = []
        if node.left is not None:
            children.append(node.left)
        if node.right is not None:
            children.append(node.right)
        if node.center is not None:
            children.append(node.center)

        for i, child in enumerate(children):
            is_last = (i == len(children) - 1)
            if child.is_leaf:
                connector = "└" if is_last else "├"
                bl = f"  [{child.branch_length:.4f}]"
                lines.append(f"{prefix}  {connector}── {child.name}{bl}")
            else:
                connector = "└" if is_last else "├"
                bl = f"  [{child.branch_length:.4f}]" if child.branch_length > 0 else ""
                lines.append(f"{prefix}  {connector}─┬{bl}")
                sub = simple_ascii_tree_inner(child, prefix + ("    " if is_last else "  │ "))
                lines.append(sub)

    return "\n".join(lines)


def simple_ascii_tree_inner(node: TreeNode, prefix: str) -> str:
    """Helper for simple_ascii_tree that renders children of an internal node."""
    lines: list[str] = []

    children: list[TreeNode] = []
    if node.left is not None:
        children.append(node.left)
    if node.right is not None:
        children.append(node.right)
    if node.center is not None:
        children.append(node.center)

    for i, child in enumerate(children):
        is_last = (i == len(children) - 1)
        connector = "└" if is_last else "├"

        if child.is_leaf:
            bl = f"  [{child.branch_length:.4f}]"
            lines.append(f"{prefix}{connector}── {child.name}{bl}")
        else:
            bl = f"  [{child.branch_length:.4f}]" if child.branch_length > 0 else ""
            lines.append(f"{prefix}{connector}─┬{bl}")
            new_prefix = prefix + ("    " if is_last else "│   ")
            sub = simple_ascii_tree_inner(child, new_prefix)
            lines.append(sub)

    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Tree comparison utilities
# ---------------------------------------------------------------------------

def get_leaf_names(node: TreeNode) -> set[str]:
    """Collect all leaf names from a tree."""
    if node.is_leaf:
        return {node.name}
    names: set[str] = set()
    if node.left is not None:
        names |= get_leaf_names(node.left)
    if node.right is not None:
        names |= get_leaf_names(node.right)
    if node.center is not None:
        names |= get_leaf_names(node.center)
    return names


def get_bipartitions(node: TreeNode) -> list[tuple[frozenset[str], frozenset[str]]]:
    """Extract all bipartitions (splits) from the tree for comparison.

    Each internal edge defines a split of the taxa into two groups.

    Args:
        node: Root TreeNode.

    Returns:
        List of (set_a, set_b) tuples representing splits.
    """
    all_leaves = get_leaf_names(node)
    splits: list[tuple[frozenset[str], frozenset[str]]] = []

    def _collect(n: TreeNode) -> frozenset[str]:
        if n.is_leaf:
            return frozenset({n.name})
        leaves: set[str] = set()
        for child in [n.left, n.right, n.center]:
            if child is not None:
                child_leaves = _collect(child)
                # Only record non-trivial splits (both sides have >1 taxon)
                complement = frozenset(all_leaves - child_leaves)
                if len(child_leaves) > 1 and len(complement) > 1:
                    split = (child_leaves, complement)
                    # Normalize: smaller set first
                    if len(split[0]) > len(split[1]):
                        split = (split[1], split[0])
                    if split not in splits:
                        splits.append(split)
                leaves |= child_leaves
        return frozenset(leaves)

    _collect(node)
    return splits


def compare_trees(upgma_root: TreeNode, nj_root: TreeNode) -> str:
    """Compare UPGMA and NJ trees and generate a comparison report.

    Args:
        upgma_root: Root of the UPGMA tree.
        nj_root: Root of the NJ tree.

    Returns:
        Comparison report string.
    """
    lines: list[str] = []

    upgma_splits = get_bipartitions(upgma_root)
    nj_splits = get_bipartitions(nj_root)

    # Convert to comparable form
    upgma_set = set()
    for a, b in upgma_splits:
        key = (a, b) if a < b else (b, a)
        upgma_set.add(key)

    nj_set = set()
    for a, b in nj_splits:
        key = (a, b) if a < b else (b, a)
        nj_set.add(key)

    shared = upgma_set & nj_set
    only_upgma = upgma_set - nj_set
    only_nj = nj_set - upgma_set

    lines.append(f"  Total UPGMA bipartitions:   {len(upgma_set)}")
    lines.append(f"  Total NJ bipartitions:      {len(nj_set)}")
    lines.append(f"  Shared bipartitions:        {len(shared)}")
    lines.append("")

    if shared:
        lines.append("  Shared groupings (both methods agree):")
        for a, b in sorted(shared, key=lambda x: len(x[0])):
            group = ", ".join(sorted(a))
            lines.append(f"    ({group})")
    lines.append("")

    if only_upgma:
        lines.append("  Groupings unique to UPGMA:")
        for a, b in sorted(only_upgma, key=lambda x: len(x[0])):
            group = ", ".join(sorted(a))
            lines.append(f"    ({group})")
        lines.append("")

    if only_nj:
        lines.append("  Groupings unique to NJ:")
        for a, b in sorted(only_nj, key=lambda x: len(x[0])):
            group = ", ".join(sorted(a))
            lines.append(f"    ({group})")
        lines.append("")

    lines.append("  Key differences:")
    lines.append("  - UPGMA assumes a molecular clock (constant evolution rate).")
    lines.append("    This produces an ultrametric tree (all tips equidistant from root).")
    lines.append("  - Neighbor-Joining does NOT assume a molecular clock.")
    lines.append("    Branch lengths can vary freely, better reflecting real evolution.")
    lines.append("  - When evolution rates differ across lineages, NJ is generally")
    lines.append("    more accurate than UPGMA.")

    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    """Main entry point."""
    script_dir = os.path.dirname(os.path.abspath(__file__))
    project_dir = os.path.dirname(script_dir)
    default_input = os.path.join(project_dir, "data", "sequences.fasta")

    parser = argparse.ArgumentParser(
        description="Build phylogenetic trees using UPGMA and Neighbor-Joining."
    )
    parser.add_argument(
        "--input", "-i",
        default=default_input,
        help="Path to FASTA file with aligned sequences (default: data/sequences.fasta)",
    )
    parser.add_argument(
        "--output", "-o",
        default=None,
        help="Save output to this file (default: print to stdout)",
    )

    args = parser.parse_args()

    # --- Validate input ---
    if not os.path.isfile(args.input):
        print(f"ERROR: Input file not found: {args.input}", file=sys.stderr)
        sys.exit(1)

    sep = "=" * 70
    sub_sep = "-" * 70
    output_lines: list[str] = []

    def out(text: str = "") -> None:
        output_lines.append(text)
        print(text)

    out(sep)
    out("           PHYLOGENETIC TREE BUILDER")
    out(sep)
    out()

    # --- Read sequences ---
    out(f"Reading sequences from: {os.path.basename(args.input)}")
    sequences = parse_fasta(args.input)
    out(f"  Found {len(sequences)} sequences:")
    for seq in sequences:
        out(f"    {seq.name} ({seq.length} residues)")
    out()

    if len(sequences) < 3:
        out("ERROR: At least 3 sequences are required to build a tree.")
        sys.exit(1)

    # --- Compute distance matrix ---
    out(sub_sep)
    out("  PAIRWISE DISTANCE MATRIX (p-distance)")
    out(sub_sep)
    out()

    names, dist_matrix = compute_distance_matrix(sequences)
    out(format_distance_matrix(names, dist_matrix))
    out()

    # --- Build UPGMA tree ---
    out(sub_sep)
    out("  UPGMA TREE")
    out(sub_sep)
    out()

    upgma_tree = build_upgma(names[:], [row[:] for row in dist_matrix])
    upgma_newick = to_newick(upgma_tree)
    out(f"Newick format:")
    out(f"  {upgma_newick}")
    out()
    out("ASCII visualization:")
    out(simple_ascii_tree(upgma_tree))
    out()

    # --- Build NJ tree ---
    out(sub_sep)
    out("  NEIGHBOR-JOINING TREE")
    out(sub_sep)
    out()

    nj_tree = build_neighbor_joining(names[:], [row[:] for row in dist_matrix])
    nj_newick = to_newick(nj_tree)
    out(f"Newick format:")
    out(f"  {nj_newick}")
    out()
    out("ASCII visualization:")
    out(simple_ascii_tree(nj_tree))
    out()

    # --- Compare trees ---
    out(sub_sep)
    out("  TREE COMPARISON: UPGMA vs NEIGHBOR-JOINING")
    out(sub_sep)
    out()
    out(compare_trees(upgma_tree, nj_tree))
    out()

    out(sep)
    out("  END OF ANALYSIS")
    out(sep)

    # --- Save output if requested ---
    if args.output:
        output_dir = os.path.dirname(args.output)
        if output_dir:
            os.makedirs(output_dir, exist_ok=True)
        with open(args.output, "w") as fh:
            fh.write("\n".join(output_lines))
        print(f"\nOutput saved to: {args.output}")


if __name__ == "__main__":
    main()
