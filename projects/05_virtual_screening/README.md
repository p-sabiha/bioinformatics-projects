Can docking recover a known human CDK2 binding pose and distinguish stronger inhibitors from weak ones?

![Crystal and independently redocked SU9516](results/figures/overlay.png)

**SU9516 redocked within 1.26 Å** of its crystal pose. For 210 stronger and 25 weak inhibitors, ROC AUC was **0.811 for Vina, 0.817 for fewer rotatable bonds and 0.500 for constant scoring**. This post hoc check exposed an imbalance in flexibility (median 4 versus 9 rotatable bonds).

Within the stronger group, rank agreement was modest (Spearman ρ 0.214 versus 0 expected at random). Candidates filled all ten leading positions versus 8.94 expected by chance.

[Control](results/tables/control.csv) · [All scores](results/tables/screen.csv) · [Validation](results/tables/validation.csv) · [MMFF status](results/tables/preparation.csv)

### Reproduce

Use **Linux x86-64 or WSL2** with the pinned tools, or follow the [Apple Silicon instructions](../../env/README.md). Run `python run.py` here. Vina searches six compounds at a time. [Study guide](LEARN.md)

### Verified inputs

| File | Bytes |
|---|---:|
| [PDB 3PY0, human CDK2, 1.75 Å](https://files.rcsb.org/download/3PY0.pdb) | 245,187 |
| [Bound SU9516, chain A residue 301](https://models.rcsb.org/v1/3py0/ligand?auth_asym_id=A&auth_seq_id=301&encoding=sdf) | 2,417 |
| [ChEMBL target CHEMBL301](https://www.ebi.ac.uk/chembl/api/data/target/CHEMBL301.json) | 71,143 |
| [First 1,000 exact binding IC₅₀ records](https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id=CHEMBL301&standard_type=IC50&standard_units=nM&standard_relation=%3D&assay_type=B&limit=1000&only=activity_id,molecule_chembl_id,canonical_smiles,standard_value,standard_relation,standard_type,standard_units,target_chembl_id,assay_type,data_validity_comment&offset=0) | 387,811 |

### Design

- Check all 18 ligand heavy atoms against the crystal. Prepare rigid chain A with Open Babel, removing heteroatoms and water.
- Rebuild SU9516 from SMILES. Redock in a 22 Å cube centered on the original site. Calculate symmetry-aware RMSD in the receptor frame without ligand superposition.
- Require all retained measurements per molecule to agree on the group. Candidates have IC₅₀ ≤1,000 nM and weak comparators ≥10,000 nM.
- Exclude flagged records, mixtures, duplicate structures, Lipinski failures and PAINS alerts.
- Estimate protonation at pH 7.4, embed with RDKit ETKDG, attempt up to 300 MMFF iterations and prepare PDBQT with Meeko.
- Search with AutoDock Vina 1.2.7, seed 42, exhaustiveness 8 for the control and 2 for the library. Rank by lowest score and render ten poses in PyMOL.

### Limits

MMFF converged for SU9516 and 203 library molecules. Docking used the last geometry for 22 candidates and 10 comparators that hit the iteration limit.

The first eligible compounds can overrepresent particular scaffolds. Open Babel flagged aromatic bond perception in the receptor. Residues 37–40 remain unresolved. RDKit also warned about a charge state during embedding. The [top ten](results/tables/top10.csv) include physicochemical descriptors relevant to ADMET review. They cannot establish safety, selectivity or exposure.

![Score distribution](results/figures/scores.png)
![Activity comparison](results/figures/activity.png)
![Ten top poses](results/figures/poses.png)
