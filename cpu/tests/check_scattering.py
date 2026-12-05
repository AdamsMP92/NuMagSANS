import argparse
import csv
import math
import re
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

INPUT_TEMPLATE = Path(__file__).resolve().parents[2] / "src" / "NuMagSANSInputTemplate.conf"
N_Q, N_THETA = 3, 5
N_R, N_ALPHA = 4, 5
Q_MAX = math.pi / 2
VOLUME_M3 = 1e-24
FM_TO_M = 1e-15
PER_M_TO_PER_CM = 1e-2
MAGNETIC_LENGTH_M = 9.2740100783e-24 * 2.91e8  # mu_B b_H for a moment of one Bohr magneton
SANS_OUTPUTS = (
    "Nuclear_1D",
    "Nuclear_2D",
    "Unpolarized_1D",
    "Unpolarized_2D",
    "NuclearMagnetic_1D",
    "NuclearMagnetic_2D",
)
SAXS_OUTPUTS = ("SAXS_1D", "SAXS_2D", "SAXS_Corr_1D", "SAXS_Corr_2D", "SAXS_PairDist_1D")


def write_points(directory, rows):
    samples = directory / "obj_1" / "data_1.dat"
    samples.parent.mkdir(parents=True)
    samples.write_text(rows, encoding="ascii")


def run_scattering(
    binary, workdir, name, kernel, *, nuclear=False, magnetic=False, saxs=False, outputs=(), q_min=0, n_theta=N_THETA
):
    template = INPUT_TEMPLATE.read_text(encoding="utf-8")
    settings = dict(re.findall(r"^\s*([A-Za-z_]\w*)\s*=\s*([^;\r\n]*);", template, re.MULTILINE))
    for key in settings:
        if key.endswith(("_1D", "_2D")):
            settings[key] = 0

    result_dir = workdir / name
    settings.update(
        NucDataPath=workdir / "nuc",
        MagDataPath=workdir / "mag",
        Xray_SLD_Path=workdir / "xray",
        NucData_activate=int(nuclear),
        MagData_activate=int(magnetic),
        Xray_SLD_activate=int(saxs),
        StructData_activate=0,
        RotData_activate=0,
        Angular_Spec=0,
        Fourier_Gamma=0,
        Fourier_Approach="atomistic",
        Loop_Modus=0,
        User_Selection="{1}",
        XYZ_Unit_Factor=1,
        RotMat_alpha=0,
        RotMat_beta=0,
        RotMat_gamma=0,
        Number_Of_q_Points=N_Q,
        Number_Of_theta_Points=n_theta,
        Number_Of_r_Points=N_R,
        Number_Of_alpha_Points=N_ALPHA,
        q_min=q_min,
        q_max=Q_MAX,
        r_max=1,
        Scattering_Volume_V=VOLUME_M3,
        foldernameSANSData=result_dir,
        SANSData_Output_Format="csv",
    )
    settings.update(dict.fromkeys(outputs, 1))
    config = workdir / f"{name}.conf"
    config.write_text("".join(f"{key} = {value};\n" for key, value in settings.items()), encoding="utf-8")
    result = subprocess.run([binary, config], cwd=workdir, capture_output=True, text=True, timeout=8)
    if result.returncode != 0 or f"run: {kernel}\n" not in result.stdout:
        raise AssertionError(
            f"{name}: expected {kernel}, exit status {result.returncode}\n{result.stdout[-3000:]}\n{result.stderr}"
        )
    return result_dir


def read_table(path, expected_length, required_columns):
    with path.open(newline="", encoding="utf-8") as file:
        reader = csv.DictReader(file)
        assert set(required_columns) <= set(reader.fieldnames or ()), f"{path}: missing columns {reader.fieldnames}"
        rows = [{key: float(value) for key, value in row.items()} for row in reader]
    assert len(rows) == expected_length, f"{path}: expected {expected_length} rows, got {len(rows)}"
    assert all(math.isfinite(value) for row in rows for value in row.values()), f"{path}: non-finite value"
    return rows


def assert_close(actual, expected, label, *, abs_tol=1e-20):
    assert math.isclose(actual, expected, rel_tol=2e-5, abs_tol=abs_tol), f"{label}: got {actual}, expected {expected}"


def two_point_intensity(qz, scattering_length_m):
    # Two equal lengths at z = +/-1 nm give the amplitude 2 b cos(qz * 1 nm).
    amplitude = 2 * scattering_length_m * math.cos(qz)
    return amplitude**2 / VOLUME_M3 * PER_M_TO_PER_CM


def check_analytic_curve(path, column, reference, *, q_min=0, n_theta=N_THETA):
    rows = read_table(path, N_Q * n_theta, ("qz", column))
    for index, row in enumerate(rows):
        q_index, theta_index = divmod(index, n_theta)
        q = q_min + q_index * (Q_MAX - q_min) / (N_Q - 1)
        theta = theta_index * 2 * math.pi / (n_theta - 1)
        qz = q * math.cos(theta)
        assert_close(row["qz"], qz, f"{path} row {index + 1} qz", abs_tol=1e-6)
        assert_close(row[column], reference(qz, theta), f"{path} row {index + 1} {column}")


def test_analytic(binary, workdir):
    write_points(workdir / "xray", "0 0 -1 1\n0 0 1 1\n")
    result = run_scattering(
        binary, workdir, "analytic", "Atomistic_SAXS_Kernel_dilute", saxs=True, outputs=("SAXS_2D",)
    )
    check_analytic_curve(result / "SAXS_1" / "SAXS2D.csv", "I_SAXS", lambda qz, _: two_point_intensity(qz, FM_TO_M))


def test_nuclear(binary, workdir):
    write_points(workdir / "nuc", "0 0 -1 2\n0 0 1 2\n")
    result = run_scattering(
        binary, workdir, "nuclear", "Atomistic_NucSANS_Kernel_dilute", nuclear=True, outputs=("Nuclear_2D",)
    )
    check_analytic_curve(result / "SANS_1" / "SANS2D.csv", "S_N", lambda qz, _: two_point_intensity(qz, 2 * FM_TO_M))


def test_magnetic(binary, workdir):
    write_points(workdir / "mag", "0 0 -1 0 0 1\n0 0 1 0 0 1\n")
    q_min = math.pi / 6
    n_theta = 9
    result = run_scattering(
        binary,
        workdir,
        "magnetic",
        "Atomistic_MagSANS_Kernel_dilute",
        magnetic=True,
        outputs=("Unpolarized_2D",),
        q_min=q_min,
        n_theta=n_theta,
    )
    # Projecting a z-directed moment perpendicular to q gives a sin(theta)^2 intensity factor.
    check_analytic_curve(
        result / "SANS_1" / "SANS2D.csv",
        "S_M",
        lambda qz, theta: two_point_intensity(qz, MAGNETIC_LENGTH_M) * math.sin(theta) ** 2,
        q_min=q_min,
        n_theta=n_theta,
    )


def compare_outputs(joint, separate, directory, tables):
    for name, length, columns in tables:
        joint_path = joint / directory / name
        actual = read_table(joint_path, length, columns)
        reference_path = separate / directory / name
        expected = read_table(reference_path, length, columns)
        for column in columns:
            assert any(row[column] != 0 for row in expected), f"{reference_path}: {column} contains only zeros"
        for index, (actual_row, expected_row) in enumerate(zip(actual, expected), start=1):
            assert actual_row.keys() == expected_row.keys(), f"{joint_path}: column names differ"
            for key, expected_value in expected_row.items():
                assert_close(actual_row[key], expected_value, f"{joint_path} row {index} {key}")


def test_combined(binary, workdir):
    write_points(workdir / "nuc", "0 0 -1 2\n0 0 1 2\n")
    write_points(workdir / "mag", "0 0 -1 0 1 0.2\n0 0 1 0.4 0.3 1\n")
    write_points(workdir / "xray", "0 0 -1 1\n0 0 0 0.5\n0 0 1 1\n")

    sans = run_scattering(
        binary, workdir, "sans", "Atomistic_NuMagSANS_Kernel_dilute", nuclear=True, magnetic=True, outputs=SANS_OUTPUTS
    )
    saxs = run_scattering(binary, workdir, "saxs", "Atomistic_SAXS_Kernel_dilute", saxs=True, outputs=SAXS_OUTPUTS)
    joint = run_scattering(
        binary,
        workdir,
        "joint",
        "Atomistic_NuMagSAS_Kernel_dilute",
        nuclear=True,
        magnetic=True,
        saxs=True,
        outputs=SANS_OUTPUTS + SAXS_OUTPUTS,
    )

    compare_outputs(
        joint,
        sans,
        "SANS_1",
        (
            ("SANS1D.csv", N_Q, ("I_N", "I_M", "I_NM")),
            ("SANS2D.csv", N_Q * N_THETA, ("S_N", "S_M", "S_NM")),
        ),
    )
    compare_outputs(
        joint,
        saxs,
        "SAXS_1",
        (
            ("SAXS1D.csv", N_Q, ("I_SAXS",)),
            ("SAXS2D.csv", N_Q * N_THETA, ("I_SAXS",)),
            ("Corr1D.csv", N_R, ("p_SAXS", "c_SAXS")),
            ("Corr2D.csv", N_R * N_ALPHA, ("C_SAXS",)),
        ),
    )


if __name__ == "__main__":
    tests = {"analytic": test_analytic, "nuclear": test_nuclear, "magnetic": test_magnetic, "combined": test_combined}
    parser = argparse.ArgumentParser(description="Check scattering from the standalone CPU executable.")
    parser.add_argument("case", choices=tuple(tests))
    parser.add_argument("binary", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory(prefix="numagsans-cpu-test-") as directory:
        tests[args.case](args.binary.resolve(), Path(directory))
