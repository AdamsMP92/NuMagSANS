"""Generate spinel geometry and prescribed atomic moments with SystemDesigner."""

import argparse
from pathlib import Path

import numpy as np

from NuMagSANS.SystemDesigner.Workflows import write_spinel_atomistic_system

RADIUS_NM = 4.96


def theta_b(x, y, z):
    """Increase the demo polar angle towards the particle surface."""
    return np.deg2rad(20.0) * (x**2 + y**2 + z**2) / RADIUS_NM**2


def phi_b(x, y, z):
    """Vary the demo azimuth along the local z-axis."""
    return np.pi * z / RADIUS_NM


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path("Playground_Spinel_Atomistic"))
    args = parser.parse_args()

    # Fe_A reverses the local Fe_B direction. Magnitudes are in Bohr magnetons.
    moments_by_atomtype = {
        "Fe_A": {
            "magnitude": 5.0,
            "theta": lambda x, y, z: np.pi - theta_b(x, y, z),
            "phi": lambda x, y, z: np.pi + phi_b(x, y, z),
        },
        "Fe_B": {"magnitude": 5.0, "theta": theta_b, "phi": phi_b},
        "O": {"magnitude": 0.0},
    }
    summary = write_spinel_atomistic_system(
        args.output_dir,
        R_mean=RADIUS_NM,
        a=0.835,
        u=0.25,
        moments_by_atomtype=moments_by_atomtype,
    )
    print(f"Wrote geometry to {summary['object_summary']['objects_dir']}")
    print(f"Wrote atomic moments to {summary['magnetization_summary']['mag_dir']}")


if __name__ == "__main__":
    main()
