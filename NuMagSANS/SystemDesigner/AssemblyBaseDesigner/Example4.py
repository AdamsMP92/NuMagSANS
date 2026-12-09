"""Generate and display the schematic SARS_COV2_model demo with PyVista.

Run with ``python -m NuMagSANS.SystemDesigner.AssemblyBaseDesigner.Example4``.
"""

import argparse
import csv
from pathlib import Path

import numpy as np

from ..CrystalDesigner import crystal_base
from ..CrystalDesigner.CrystalPlot import scatter_plot_crystal
from .AssemblyBaseTemplates import write_sars_cov2_model_base


def main():
    parser = argparse.ArgumentParser(description="View a schematic shell and its interior in PyVista.")
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument(
        "--shell-only", action="store_true", help="Omit spike projections and default to an empty interior."
    )
    parser.add_argument(
        "--interior",
        choices=("helix", "ellipsoid", "empty"),
        help="Interior geometry. The default is helix unless --shell-only is set.",
    )
    parser.add_argument("--clip", action="store_true", help="Enable a movable clipping plane in the PyVista viewer.")
    args = parser.parse_args()
    # Illustrative dimensions in nm on a coarse grid.
    diameter = 100.0
    spacing = 1.0
    interior = args.interior or ("empty" if args.shell_only else "helix")
    variant = "shell" if args.shell_only else "with_spikes"
    if interior != "empty":
        variant += f"_{interior}"
    output_dir = (args.output_dir or Path(f"Playground_SARS_COV2_model_{diameter:g}nm") / variant).resolve()

    summary = write_sars_cov2_model_base(
        R=diameter / 2,
        thickness=5.0,
        a=spacing,
        atomtype="shell",
        spike_atomtype=None if args.shell_only else "spike_proxy",
        interior=interior,
        n_objects=1,
        output_dir=output_dir,
    )
    object_dir = Path(summary["objects_dir"]) / "Object_1"
    positions = np.loadtxt(object_dir / "pos.csv", delimiter=",", skiprows=1, ndmin=2)
    with (object_dir / "atomtype.csv").open(newline="") as file:
        atomtypes = np.array([row["atomtype"] for row in csv.DictReader(file)])

    clip_origin = None
    if args.clip and interior != "empty":
        front = positions[atomtypes == "n_proxy", 0].max()
        clip_origin = (float(front + spacing / 2), 0.0, 0.0)
    print(f"Wrote {len(positions)} labeled points to {object_dir}")
    scatter_plot_crystal(
        crystal_base(*positions.T, atomtype=atomtypes),
        f"SARS-CoV-2-inspired model with a {diameter:g} nm shell ({interior} interior)",
        clip=args.clip,
        clip_origin=clip_origin,
    )


if __name__ == "__main__":
    main()
