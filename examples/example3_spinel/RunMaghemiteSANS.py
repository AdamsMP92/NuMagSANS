"""Compute azimuthally averaged magnetic SANS from an atomistic maghemite sphere."""

import argparse
from math import pi
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure

from NuMagSANS import NuMagSANS
from NuMagSANS.SystemDesigner.AssemblyBase_Magnetization_Setter import write_atomistic_magnetization_data
from NuMagSANS.SystemDesigner.Workflows import write_spinel_atomistic_system

RADIUS_NM = 4.96
FE_MOMENT_MUB = 5.0
CANTING_MAX_DEG = 20.0
CANTING_SEED = 43


def canted_moment_rules():
    """Draw independent Fe directions uniformly in solid angle about each sublattice axis."""
    rng = np.random.default_rng(CANTING_SEED)
    min_cosine = np.cos(np.deg2rad(CANTING_MAX_DEG))

    def tilt(x, _y, _z):
        return np.arccos(rng.uniform(min_cosine, 1.0, size=x.shape))

    def azimuth(x, _y, _z):
        return rng.uniform(0.0, 2 * pi, size=x.shape)

    return {
        "Fe_A": {"magnitude": FE_MOMENT_MUB, "theta": lambda x, y, z: pi - tilt(x, y, z), "phi": azimuth},
        "Fe_B": {"magnitude": FE_MOMENT_MUB, "theta": tilt, "phi": azimuth},
        "O": {"magnitude": 0.0},
    }


def write_comparison(output_dir, collinear_curve, canted_curve):
    q, collinear = np.loadtxt(collinear_curve, delimiter=",", skiprows=1, unpack=True)
    q_canted, canted = np.loadtxt(canted_curve, delimiter=",", skiprows=1, unpack=True)
    if not np.array_equal(q, q_canted):
        raise ValueError("The collinear and canted SANS curves use different q grids.")

    csv_path = output_dir / "MaghemiteSANS_Comparison.csv"
    np.savetxt(
        csv_path,
        np.column_stack((q, collinear, canted)),
        delimiter=",",
        header="q_nm^-1,I_M_collinear_cm^-1,I_M_canted_cm^-1",
        comments="",
        fmt="%.8g",
    )

    figure = Figure(figsize=(7.5, 5.4), layout="constrained")
    intensity_axis, ratio_axis = figure.subplots(2, 1, sharex=True, gridspec_kw={"height_ratios": [2.4, 1]})
    intensity_axis.set_title(f"Maghemite nanosphere, R = {RADIUS_NM:g} nm")
    intensity_axis.semilogy(q, collinear, color="#155785", label="Collinear")
    intensity_axis.semilogy(q, canted, "--", color="#ad411f", label=f"Random canting up to {CANTING_MAX_DEG:g}°")
    intensity_axis.set_ylabel(r"$I_\mathrm{M}(q)$ ($\mathrm{cm}^{-1}$)")
    intensity_axis.legend(frameon=False)
    ratio_axis.plot(q, canted / collinear, color="#ad411f")
    ratio_axis.axhline(1.0, color="0.45", linestyle=":")
    ratio_axis.set(xlabel=r"$q$ ($\mathrm{nm}^{-1}$)", ylabel=r"$I_\mathrm{canted} / I_\mathrm{collinear}$")
    for axis in (intensity_axis, ratio_axis):
        axis.grid(alpha=0.25)

    plot_path = output_dir / "MaghemiteSANS_Comparison.png"
    figure.savefig(plot_path, dpi=180)
    print(f"Wrote comparison to {csv_path} and {plot_path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--executable", type=Path, help="Override the NuMagSANS CPU executable path.")
    parser.add_argument(
        "--compare-canting", action="store_true", help="Compare collinear and canted moments on the Disch SANS q grid."
    )
    args = parser.parse_args()

    default_dir = Path(
        "Playground_Maghemite_Disch_Comparison" if args.compare_canting else "Playground_Maghemite_Collinear"
    )
    output_dir = (args.output_dir or default_dir).resolve()
    sim = NuMagSANS(executable=args.executable, workdir=output_dir, backend="cpu")
    if not sim.executable.is_file():
        parser.error(f"Set --executable to the NuMagSANS executable. No file found at {sim.executable}.")

    # Prescribe a collinear ferrimagnet with the net moment along the +z field.
    summary = write_spinel_atomistic_system(
        output_dir,
        R_mean=RADIUS_NM,
        a=0.835,
        u=0.25,
        b_vacancy_fraction=1 / 6,
        vacancy_seed=42,
        moments_by_atomtype={
            "Fe_A": {"magnitude": FE_MOMENT_MUB, "theta": pi},
            "Fe_B": {"magnitude": FE_MOMENT_MUB, "theta": 0.0},
            "O": {"magnitude": 0.0},
        },
    )

    mag_dir = Path(summary["magnetization_summary"]["mag_dir"])
    q_min, q_max, n_q = 0.01, 2.0, 200
    states = [1]
    if args.compare_canting:
        write_atomistic_magnetization_data(
            assembly_dir=summary["object_summary"]["objects_dir"],
            moments_by_atomtype=canted_moment_rules(),
            output_file="m_2.csv",
        )
        # Approximate range of the nanosphere data in Disch et al. (2012), Fig. 4(a).
        # The plotted 0.0085-0.24 inverse angstrom range is converted to inverse nm.
        q_min, q_max, n_q = 0.085, 2.4, 464
        states.append(2)

    sans_dir = output_dir / "NuMagSANS_Output"
    config = sim.write_config(
        output_dir / "MaghemiteSANS.conf",
        MagData_activate=1,
        MagDataPath=str(mag_dir),
        Exclude_Zero_Moments=1,
        Fourier_Approach="atomistic",
        Scattering_Volume_V=4 * pi / 3 * (RADIUS_NM * 1e-9) ** 3,
        Number_Of_q_Points=n_q,
        Number_Of_theta_Points=73,
        Number_Of_r_Points=2,
        Number_Of_alpha_Points=2,
        q_min=q_min,
        q_max=q_max,
        User_Selection=states,
        foldernameSANSData=str(sans_dir),
        enable_outputs=["Unpolarized_1D"],
    )
    sim.run(config)
    curves = [sans_dir / f"SANS_{state}" / "SANS1D.csv" for state in states]
    for curve in curves:
        if not curve.is_file():
            raise FileNotFoundError(f"NuMagSANS did not produce the 1D curve at {curve}.")
        print(f"Wrote azimuthally averaged magnetic I(q) to {curve}")

    if args.compare_canting:
        write_comparison(output_dir, *curves)
        collinear_mz, canted_mz = (
            np.loadtxt(mag_dir / "Object_1" / f"m_{state}.csv", usecols=5).sum() for state in states
        )
        change = canted_mz / collinear_mz - 1.0
        print(f"Net moment along +z (µ_B) went from {collinear_mz:.2f} to {canted_mz:.2f} ({change:+.2%}).")


if __name__ == "__main__":
    main()
