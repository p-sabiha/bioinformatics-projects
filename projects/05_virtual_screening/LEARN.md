# Can a docking score tell strong and weak CDK2 inhibitors apart?

Human cells copy DNA before dividing. Cyclin-dependent kinase 2 (CDK2) helps control
that transition. A kinase transfers a phosphate group from ATP to a protein. An inhibitor
that occupies the ATP pocket can interfere with that reaction. Many kinases have similar
pockets, so fitting CDK2 alone tells us little about selectivity.

[Structure 3PY0](https://www.rcsb.org/structure/3PY0) shows human CDK2 with the
inhibitor SU9516. Its three-letter identifier is `SU9`. The coordinates describe one
experimentally observed arrangement, called a **pose**. Two questions follow.

1. If we remove SU9 and rebuild its geometry, can docking recover that pose?
2. If we repeat the search with other molecules, do stronger inhibitors usually rank
   ahead of weaker ones?

Those questions need separate controls. A procedure can recover a familiar pose and
still rank an unfamiliar chemical series poorly.

## Why use docking?

A fingerprint similarity search would ask which compounds resemble a known inhibitor.
Docking lets us inspect how a different scaffold might occupy the same pocket. Vina
samples translations, rotations and bond torsions, then estimates how favorable each
pose is. Keeping the protein rigid makes a batch screen practical on a laptop. Molecular
dynamics could explore how the protein and water move over time, at considerably
greater computational cost.

Two measurements in the tables have different meanings.

- **IC50 in nM** is the concentration that reduces an assay's signal by half.
  Lower values indicate stronger inhibition under those assay conditions. Changing
  the ATP concentration or assay protocol can change the result.
- **Vina score in kcal/mol** is a model estimate. More negative scores rank first.
  A small score difference can reflect uncertainty in a pose, the assumed protonation
  state or the scoring function. Do not convert these values into predicted IC50s.

## Trace one molecule through the code

Start in [run.py](run.py). In `dock(DATA, *download())`, Python evaluates
[download()](data/download.py) first. The star unpacks three returned objects into
separate arguments for the receptor, native ligand and assay records.

1. [receptor.py](src/receptor.py) checks the ligand formula and the coordinates of its
   18 heavy atoms against residue 301 in chain A. The SDF supplies chemical bonds and
   the PDB supplies the experimental frame of reference. Keeping protein `ATOM` records
   removes the bound ligand and waters. Open Babel prepares the rigid receptor in
   PDBQT, a format that adds charges and docking atom types.
2. [library.py](src/library.py) checks the human target and reads one page of ChEMBL
   binding assays. It keeps exact, positive IC50 values in nM, excludes flagged
   measurements and multicomponent structures, then groups by compound. Every
   retained measurement on this page must be at most 1,000 nM for a candidate or
   at least 10,000 nM for a weak comparator. The median summarizes repeats. Try
   tracing `CHEMBL102047` through [the test fixture](tests/fixtures/ic50.json).
3. [screen.py](src/screen.py) checks duplicate structures, molecular weight, estimated
   lipophilicity and hydrogen-bond donors and acceptors. PAINS alerts flag patterns
   associated with assay interference. Open Babel estimates a protonation state at
   pH 7.4 for each library compound. RDKit builds a 3D shape from its SMILES string
   using ETKDG, then attempts to lower its energy with the MMFF94 force field.
   Meeko converts the resulting structure to PDBQT.
4. In `dock()`, the average of SU9's heavy-atom coordinates defines the center of a
   22 Å cube. The control starts from a newly embedded SU9 structure. The known
   pocket provides a location, so this tests pose recovery at a known site. The
   library search uses the first eligible compounds per group. Each worker runs
   Vina on a separate input and reads its best score. The control uses a search
   effort (`exhaustiveness`) of 8 and the screen uses 2. The control therefore has
   more opportunity to find a good pose than any library molecule.
5. [run.py](run.py) records the control, sorts all screened molecules by score and
   keeps the first ten regardless of their assay labels. [render.py](src/render.py)
   uses PyMOL to draw the overlay and ranked poses from a common viewing direction.
   A faded protein layer keeps ligand bonds visible. Check actual 3D distances before
   interpreting apparent contacts in a 2D projection.

[The activity plot](results/figures/activity.png) shows a deliberate gap between the two groups. In [validation.py](src/validation.py), the rank correlation compares IC50 and docking scores **only among the stronger compounds**. Both numbers decrease with stronger predicted or measured binding, so positive correlation means agreement. A high AUC across groups can coexist with weak ordering within one group.

## Check how geometry and library selection affect the comparison

Open [preparation.csv](results/tables/preparation.csv). The `mmff_code` comes from
`MMFFOptimizeMolecule`. Zero means minimization converged, 1 means it needed more
iterations and −1 means the force field could not be set up. SU9 converged.
CHEMBL101311 reached the 300-iteration limit, as did 31 other library compounds.
All stayed in the ranking with the coordinates reached at that point. Removing
them would drop 10 of 25 comparators but only 22 of 210 candidates, changing
the populations being compared. Convergence alone cannot verify a binding pose.

A rotatable bond allows part of a molecule to turn relative to the rest. RDKit
counts these bonds directly from the input structure. Try this from the project
folder to test how well that single descriptor separates the groups.

```python
import pandas as pd
from sklearn.metrics import roc_auc_score

scores = pd.read_csv("results/tables/screen.csv")
print(scores.groupby("group").rotatable.median())
candidate = scores.group.eq("candidate")
print(roc_auc_score(candidate, -scores.rotatable))
```

Candidates have a median of 4 rotatable bonds and weak comparators have 9.
Ranking less flexible compounds first gives ROC AUC 0.817, alongside 0.811 for
Vina and 0.500 for a constant score. We chose this comparison after inspecting
the descriptors, so it is a **post hoc check**. It identifies an imbalance in
this library. To test the added value of docking, specify both ranking rules in
advance and compare them on an independent library matched for flexibility.

## Four interview questions

**Why keep the protein fixed when measuring redocking error?** For corresponding
heavy atoms, square each 3D distance, average the squares and take the square root.
[RDKit CalcRMS](https://www.rdkit.org/docs/source/rdkit.Chem.rdMolAlign.html#rdkit.Chem.rdMolAlign.CalcRMS)
allows equivalent atom assignments while preserving the coordinates. If we first
superimposed the ligands, even a molecule displaced out of the pocket could appear
to match perfectly.

**What does the ranking AUC mean?** Draw one candidate and one weak comparator.
AUC estimates how often the candidate gets the better score, awarding half credit
for ties. The code negates Vina scores because the metric expects larger values for
positive examples. A constant scorer gives 0.5. This comparison uses a selected
page of assays and a deliberate gap between classes.

**Are the decoys inactive?** They are measured weak inhibitors in the selected
records. They may still bind. Differences in size, scaffold or assay conditions
could help separate the groups independently of binding geometry.

**Would you advance the top molecule on these data alone?** No. Molecular weight,
logP, polar surface area and flexibility provide clues about transport and solubility.
They cannot establish exposure, metabolism, toxicity or selectivity. A stronger
claim would need independent experimental evidence.

## Five exercises

Work in a separate copy so you can compare with the original tables.

1. In `library()`, change the candidate cutoff from `<= 1000` to `< 1000`. Run
   `python -m pytest tests/test_library.py`. The boundary test should fail because
   CHEMBL101311 measures exactly 1,000 nM. Restore the inclusive comparison.
2. Load `results/tables/screen.csv` and compute the AUC with `score` in place of
   `-score`. The two AUCs should sum to one, including tied pairs.
3. Remove the histogram weights in `summarize()` and label the axis in counts.
   Each group's bars should now sum to its sample count. Restore the weights and
   verify that each group's bars sum to 100 percent.
4. Compare `CalcRMS` with `GetBestRMS` on **copies** of the native and redocked
   SDF molecules after removing hydrogens. The fitted value should be no larger.
   Explain which displacement the fit could erase.
5. Add a scatter plot of molecular weight against Vina score, colored by group.
   Expect one point per screened molecule, with possible overlap. If more negative
   scores cluster among heavier molecules, repeat the comparison within similar
   weight ranges. Either trend is informative about the limits of the ranking.
