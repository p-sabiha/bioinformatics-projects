"""Screen structures, generate independent conformers and score them with Vina."""

from concurrent.futures import ThreadPoolExecutor
import subprocess
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors as D, Lipinski, rdMolAlign
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
from meeko import MoleculePreparation, PDBQTWriterLegacy, PDBQTMolecule, RDKitMolCreate

MMFF_LIMIT = 300
MMFF_STATUS = {-1: "Setup failed", 0: "Converged", 1: "Iteration limit"}


def descriptors(mol):
    return dict(
        mw=D.MolWt(mol),
        logp=D.MolLogP(mol),
        donors=Lipinski.NumHDonors(mol),
        acceptors=Lipinski.NumHAcceptors(mol),
        tpsa=D.TPSA(mol),
        rotatable=Lipinski.NumRotatableBonds(mol),
        qed=D.qed(mol),
    )


def lipinski(row):
    return row["mw"] <= 500 and row["logp"] <= 5 and row["donors"] <= 5 and row["acceptors"] <= 10


def filter_library(rows):
    params = FilterCatalogParams()
    params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
    alerts = FilterCatalog(params)
    seen = set()
    kept = []
    for row in rows:
        mol = Chem.MolFromSmiles(row["smiles"])
        if mol is None:
            continue
        key = Chem.MolToSmiles(mol)
        values = descriptors(mol)
        if key not in seen and lipinski(values) and not alerts.HasMatch(mol):
            seen.add(key)
            kept.append({**row, **values})
    return kept


def protonate(rows):
    text = "".join(f"{r['smiles']} {r['id']}\n" for r in rows)
    output = subprocess.run(
        ["obabel", "-ismi", "-osmi", "-p", "7.4"],
        input=text,
        text=True,
        capture_output=True,
        check=True,
    )
    return {ident: smiles for smiles, ident in map(str.split, output.stdout.splitlines())}


def embed(smiles, path):
    """Write the geometry reached at the fixed iteration budget and log its status."""
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    options = AllChem.ETKDGv3()
    options.randomSeed = 42
    if AllChem.EmbedMolecule(mol, options) != 0:
        raise ValueError("Embedding failed")
    code = AllChem.MMFFOptimizeMolecule(mol, maxIters=MMFF_LIMIT)
    (setup,) = MoleculePreparation().prepare(mol)
    text, ok, reason = PDBQTWriterLegacy.write_string(setup)
    if not ok:
        raise ValueError(reason)
    path.write_text(text)
    return dict(mmff_code=code, mmff_status=MMFF_STATUS[code], max_iterations=MMFF_LIMIT)


def search(receptor, center, source, dest, effort):
    box = []
    for axis, value in zip("xyz", center):
        box += ["--center_" + axis, str(value), "--size_" + axis, "22"]
    cmd = [
        "vina",
        "--receptor",
        str(receptor),
        "--ligand",
        str(source),
        "--out",
        str(dest),
        "--cpu",
        "1",
        "--seed",
        "42",
        "--num_modes",
        "1",
        "--exhaustiveness",
        str(effort),
        "--verbosity",
        "0",
        *box,
    ]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
    line = next(
        line for line in dest.read_text().splitlines() if line.startswith("REMARK VINA RESULT")
    )
    return float(line.split()[3])


def write_pose(path, output):
    pose = PDBQTMolecule.from_file(str(path), skip_typing=True)
    (mol,) = RDKitMolCreate.from_pdbqt_mol(pose)
    with Chem.SDWriter(str(output)) as writer:
        writer.write(mol, confId=0)
    return Chem.RemoveHs(mol)


def rmsd(native, pose):
    # Atom symmetry is allowed. Keep both molecules in the receptor frame.
    return rdMolAlign.CalcRMS(Chem.RemoveHs(pose), Chem.RemoveHs(native))


def prepare_ligands(directory, native, rows):
    """Preserve the screen's inclusion criteria even when minimization is incomplete."""
    directory.mkdir(exist_ok=True)
    ligand = directory / "control.pdbqt"
    control = embed(Chem.MolToSmiles(Chem.RemoveHs(native)), ligand)
    preparation = [dict(id="SU9", group="control", **control)]
    kept = filter_library(rows)
    states = protonate(kept)
    queue = []
    for group, n in [("candidate", 210), ("decoy", 25)]:
        accepted = 0
        for row in kept:
            if row["group"] != group:
                continue
            ident = row["id"]
            try:
                status = embed(states[ident], directory / f"{ident}.pdbqt")
            except (ValueError, RuntimeError, KeyError) as exc:
                print("Skipped", ident, exc)
                continue
            queue.append(row)
            preparation.append(dict(id=ident, group=group, **status))
            accepted += 1
            if accepted == n:
                break
        print(group, accepted, flush=True)
        if accepted < min(n, 200):
            raise ValueError(f"Too few usable {group} compounds")
    return queue, preparation


def dock(data, receptor, native, rows):
    directory = data / "poses"
    queue, preparation = prepare_ligands(directory, native, rows)
    center = Chem.RemoveHs(native).GetConformer().GetPositions().mean(axis=0)
    out = directory / "control_out.pdbqt"
    score = search(receptor, center, directory / "control.pdbqt", out, 8)
    error = rmsd(native, write_pose(out, data / "redocked.sdf"))
    print(f"SU9 score {score}, RMSD {error:.3f} Å", flush=True)

    def execute(row):
        ident = row["id"]
        dest = directory / f"{ident}_out.pdbqt"
        value = search(receptor, center, directory / f"{ident}.pdbqt", dest, 2)
        return {k: v for k, v in row.items() if k != "smiles"} | {"score": value}

    with ThreadPoolExecutor(max_workers=6) as pool:
        results = list(pool.map(execute, queue))
    return results, score, error, preparation
