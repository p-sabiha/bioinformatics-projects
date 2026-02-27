# Project 8: Phylogenetic Tree Builder

## Problem Statement

Phylogenetic trees depict the evolutionary relationships among a group of organisms or
sequences. Constructing accurate phylogenetic trees from molecular sequence data is a
fundamental task in bioinformatics, used in everything from tracing disease outbreaks
to understanding protein evolution.

This project implements two classical distance-based tree-building algorithms -- UPGMA
and Neighbor-Joining -- from scratch, and compares their results on a set of related
protein sequences.

## Key Concepts

### Phylogenetics
Phylogenetics is the study of evolutionary relationships among biological entities
(species, genes, proteins). A phylogenetic tree is a branching diagram showing these
relationships, where branch lengths represent evolutionary distances.

### Distance Matrix
A distance matrix stores pairwise distances between all sequences. The simplest measure
is **p-distance**: the proportion of sites at which two aligned sequences differ.

    p-distance = (number of mismatches) / (alignment length)

For closely related sequences, p-distance is a reasonable approximation of evolutionary
distance. More sophisticated models (Jukes-Cantor, Kimura) correct for multiple
substitutions at the same site.

### UPGMA (Unweighted Pair Group Method with Arithmetic Mean)
UPGMA is the simplest hierarchical clustering method for building trees:

1. Start with each sequence as its own cluster.
2. Find the two closest clusters (smallest distance).
3. Merge them into a new cluster; the branch length to each child is half the distance.
4. Update the distance matrix using the arithmetic mean of distances.
5. Repeat until only one cluster remains.

**Assumption**: UPGMA assumes a constant molecular clock (equal rates of evolution in
all lineages). This produces an **ultrametric tree** where all tips are equidistant
from the root.

### Neighbor-Joining (NJ)
Neighbor-Joining does not assume a molecular clock, making it more appropriate for
most real data:

1. Calculate the "net divergence" (r) for each taxon: the sum of its distances to all
   other taxa.
2. Compute a corrected distance matrix: D*(i,j) = D(i,j) - (r(i) + r(j)) / (n - 2)
3. Join the pair (i,j) with the smallest D* value.
4. Calculate branch lengths to each of the joined taxa.
5. Update the distance matrix for the new node.
6. Repeat until three taxa remain; connect them to form the final tree.

NJ produces an **unrooted tree** (no assumption about which direction is ancestral).

### Newick Format
The standard text representation for phylogenetic trees. Examples:
- `(A:0.1,B:0.2);` -- Two taxa A and B with branch lengths 0.1 and 0.2
- `((A:0.1,B:0.2):0.05,C:0.3);` -- A and B grouped, then joined with C

### Tree Topology
The branching pattern (topology) may differ between UPGMA and NJ when the molecular
clock assumption is violated. Comparing the two methods illustrates the impact of
assumptions on tree inference.

## Solution Approach

1. **Read** multiple aligned sequences in FASTA format.
2. **Compute** a pairwise p-distance matrix.
3. **Build** a tree using UPGMA (hierarchical clustering).
4. **Build** a tree using Neighbor-Joining.
5. **Output** both trees in Newick format.
6. **Visualize** both trees as ASCII art.
7. **Compare** topologies and branch lengths.

## Files

```
08_phylogenetic_tree_builder/
├── README.md
├── src/
│   └── phylo_builder.py      # Main script with UPGMA and NJ algorithms
├── data/
│   └── sequences.fasta       # 8 related hemoglobin sequences
└── output/                   # Directory for results
```

## How to Run

From inside the `semester-2/` folder:

| Windows (Command Prompt) | Linux / Mac (Terminal) |
|--------------------------|------------------------|
| `cd 08_phylogenetic_tree_builder` | `cd 08_phylogenetic_tree_builder` |
| `python src\phylo_builder.py` | `python3 src/phylo_builder.py` |

### Command-line options:

> **Note:** File path arguments (e.g. `data/sequences.fasta`) use forward slashes — these work on Windows too when passed as script arguments.

```
# Default run
python src/phylo_builder.py

# Custom input file
python src/phylo_builder.py --input data/sequences.fasta

# Save output to file
python src/phylo_builder.py --output output/trees.txt
```

## Expected Output

```
============================================================
         PHYLOGENETIC TREE BUILDER
============================================================

Reading sequences from: data/sequences.fasta
  Found 8 sequences.

--- PAIRWISE DISTANCE MATRIX (p-distance) ---

            Human     Mouse     Rat       Chicken   Frog      Fish      Shark     Lamprey
Human       0.0000    0.1268    0.1338    0.2746    0.3803    0.4789    0.5563    0.7394
Mouse       0.1268    0.0000    0.0563    0.2887    0.3944    0.4859    0.5634    0.7465
...

--- UPGMA TREE ---

Newick: ((((Human:0.063,(Mouse:0.028,Rat:0.028):0.035):0.074,Chicken:0.137):0.053,...);

ASCII tree:
         ┌── Human
      ┌──┤
      │  └── Mouse
   ┌──┤
   │  └── Rat
┌──┤
│  └── Chicken
┤
│  └── Frog
...

--- NEIGHBOR-JOINING TREE ---

Newick: ((Human:0.058,(Mouse:0.022,Rat:0.034):0.069):0.078,Chicken:0.195,...);

ASCII tree:
...

--- COMPARISON ---
Both methods group (Mouse, Rat) as closest pair.
UPGMA assumes molecular clock: all tips equidistant from root.
NJ does not assume clock: branch lengths vary.
```

## Skills Demonstrated

- FASTA file parsing
- Distance matrix computation
- Implementation of UPGMA algorithm
- Implementation of Neighbor-Joining algorithm
- Newick format tree output
- ASCII tree visualization (recursive rendering)
- Algorithm comparison and biological interpretation
- Matrix operations without external libraries
