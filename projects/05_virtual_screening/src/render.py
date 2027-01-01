"""Ray-trace poses in one receptor frame, then label the panels with Matplotlib."""

from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def _trace(data, folder, identifiers):
    """Runs inside headless PyMOL, independently of the analysis Python environment."""
    from pymol import cmd

    cmd.bg_color("white")
    cmd.set("auto_zoom", 0)
    cmd.set("orthoscopic", 1)
    cmd.set("ray_shadows", 0)
    cmd.set("ray_opaque_background", 0)
    cmd.set("ambient", 0.42)
    cmd.set("specular", 0.18)
    cmd.set("antialias", 2)
    cmd.set("max_threads", 3)
    cmd.set_color("teal_carbon", [0.02, 0.53, 0.47])
    cmd.set_color("coral_pose", [0.88, 0.31, 0.18])
    cmd.set_color("protein_blue", [0.39, 0.55, 0.69])
    cmd.set("ray_interior_color", "protein_blue")
    cmd.load(str(data / "receptor.pdb"), "cdk")
    cmd.load(str(data / "native.sdf"), "crystal")
    cmd.load(str(data / "redocked.sdf"), "docked")
    for i, identifier in enumerate(identifiers):
        cmd.load(str(data / "poses" / f"{identifier}.sdf"), f"hit{i}")
    cmd.remove("hydro")
    cmd.hide("everything")
    cmd.show("cartoon", "cdk")
    cmd.show("sticks", "byres (cdk within 3.5 of crystal)")
    cmd.color("protein_blue", "cdk")
    cmd.set("stick_radius", 0.10, "cdk")
    cmd.show("sticks", "not cdk")
    cmd.set("stick_radius", 0.20, "not cdk")
    cmd.color("teal_carbon", "crystal or (hit* and elem C)")
    cmd.color("coral_pose", "docked")
    cmd.orient("crystal")

    def layer(name, objects, width, height):
        cmd.disable("all")
        for obj in objects:
            cmd.enable(obj)
        cmd.png(str(folder / f"{name}.png"), width=width, height=height, dpi=150, ray=1)

    # Each pair of layers shares a projection. The protein can therefore be faded
    # without hiding bonds behind a ribbon. Never fit the docked ligand to the crystal.
    cmd.zoom("crystal or docked", buffer=1.7)
    cmd.clip("slab", 65)
    layer("background", ["cdk"], 1220, 670)
    layer("overlay", ["crystal", "docked"], 1220, 670)
    cmd.enable("all")
    # A bounding sphere keeps long, tilted poses in frame at every orientation.
    cmd.zoom("hit*", buffer=1.7, complete=1)
    cmd.clip("slab", 65)
    layer("pocket", ["cdk"], 460, 440)
    for i in range(len(identifiers)):
        layer(f"pose{i}", [f"hit{i}"], 460, 440)


def render(data: Path, figures: Path, top_ids: list[str], rmsd: float):
    """Save the redocking control and the ten ranked poses at a common viewing angle."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    from portfolio import save, style

    if len(top_ids) != 10 or len(set(top_ids)) != 10:
        raise ValueError("Expected ten distinct ChEMBL identifiers in rank order")
    style()
    with TemporaryDirectory() as temp:
        folder = Path(temp)
        subprocess.run(
            [
                "pymol",
                "-cq",
                str(Path(__file__).resolve()),
                "--",
                str(data.resolve()),
                temp,
                *top_ids,
            ],
            check=True,
        )

        def panel(ax, background, ligand):
            ax.imshow(plt.imread(folder / f"{background}.png"), alpha=0.20)
            ax.imshow(plt.imread(folder / f"{ligand}.png"))
            ax.set_axis_off()

        fig, ax = plt.subplots(figsize=(8.4, 5.4))
        panel(ax, "background", "overlay")
        ax.set_title(f"SU9516 in CDK2     |     Redocking RMSD {rmsd:.2f} Å", pad=14)
        handles = [
            Line2D([], [], color="#078678", lw=5, label="Crystal pose"),
            Line2D([], [], color="#E04F2E", lw=5, label="Vina pose"),
        ]
        ax.legend(handles=handles, loc="upper center", ncol=2, bbox_to_anchor=(0.5, 0))
        save(fig, figures / "overlay.png")

        fig, axes = plt.subplots(2, 5, figsize=(13, 6.3))
        fig.suptitle("Top ten CDK2 poses by Vina score", weight="bold", size=16)
        for i, (ax, identifier) in enumerate(zip(axes.flat, top_ids, strict=True)):
            panel(ax, "pocket", f"pose{i}")
            ax.set_title(f"{i + 1}   {identifier}", fontsize=10, pad=5)
        fig.supxlabel("Common pocket view and scale   •   Ligand carbons in teal", fontsize=11)
        save(fig, figures / "poses.png")


# PyMOL runs .py scripts in its own global namespace. Arguments follow the CLI's --.
if __name__ == "pymol":
    _trace(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3:])
