import subprocess
from pathlib import Path
from typing import Iterable


class NuMagSANS:
    FOURIER_APPROACHES = {"atomistic", "micromagnetic"}
    OUTPUT_FORMATS = {"csv", "hdf5"}

    # ------------------------------------------------------------
    # Output naming structure (mirrors C++ logic)
    # ------------------------------------------------------------

    PREFIXES = [
        "Nuclear",
        "Unpolarized",
        "Polarized",
        "NuclearMagnetic",
        "SpinFlip",
        "Chiral",
        "PM_SpinFlip",
        "MP_SpinFlip",
        "PP_NonSpinFlip",
        "MM_NonSpinFlip",
        "P_SANSPOL",
        "M_SANSPOL",
        "SAXS",
    ]

    SUFFIXES = [
        "_2D",
        "_1D",
        "_Corr_2D",
        "_Corr_1D",
        "_PairDist_1D",
    ]

    SPECIAL_OUTPUTS = ["Fourier_Gamma"]

    EULER_CONVENTIONS = {
        "xyx",
        "xzx",
        "yxy",
        "yzy",
        "zxz",
        "zyz",
        "xyz",
        "xzy",
        "yxz",
        "yzx",
        "zxy",
        "zyx",
    }
    ROT_DATA_CONVENTIONS = EULER_CONVENTIONS
    ROT_MAT_CONVENTIONS = EULER_CONVENTIONS

    @classmethod
    def generate_all_outputs(cls):
        outputs = []
        for prefix in cls.PREFIXES:
            for suffix in cls.SUFFIXES:
                outputs.append(prefix + suffix)
        outputs.extend(cls.SPECIAL_OUTPUTS)
        return outputs

    # ------------------------------------------------------------

    def __init__(
        self,
        executable: str | Path | None = None,
        workdir: str | Path | None = None,
        *,
        backend: str = "gpu",
    ):
        if backend not in ("gpu", "cpu"):
            raise ValueError(f"Unknown backend {backend!r}. Expected 'gpu' or 'cpu'.")

        # Projekt-Root bestimmen (eine Ebene über python/)
        project_root = Path(__file__).resolve().parents[1]

        if executable is None and backend == "cpu":
            executable = project_root / "build-cpu" / "NuMagSANS_CPU"

        if executable is None:
            # Bevorzuge build/NuMagSANS
            candidate = project_root / "build" / "NuMagSANS"

            if candidate.exists():
                executable = candidate
            else:
                # Fallback (falls jemand manuell kopiert hat)
                executable = project_root / "NuMagSANS"

        self.executable = Path(executable).resolve()
        self.workdir = Path(workdir).resolve() if workdir else project_root

    # ------------------------------------------------------------
    # CONFIG GENERATION
    # ------------------------------------------------------------

    def write_config(
        self,
        filename: str | Path,
        *,
        # foldernames
        NucDataPath="RealSpaceData/NucData",
        MagDataPath="RealSpaceData/MagData",
        Xray_SLD_Path="",
        StructDataFilename="RealSpaceData/StructData.csv",
        RotDataFilename="RealSpaceData/RotData.csv",
        StructDataPath="RealSpaceData/StructData",
        RotDataPath="RealSpaceData/RotData",
        RotDataConvention="zyz",
        foldernameSANSData="NuMagSANS_Output",
        SANSData_Output_Format="csv",
        # selection
        NucData_activate=0,
        MagData_activate=0,
        Xray_SLD_activate=0,
        StructData_activate=0,
        RotData_activate=0,
        FastLoad=0,
        NucData_ReplicationImport=0,
        NucData_NumberOfReplications=1,
        MagData_ReplicationImport=0,
        MagData_NumberOfReplications=1,
        Xray_SLD_ReplicationImport=0,
        Xray_SLD_NumberOfReplications=1,
        Exclude_Zero_Moments=0,
        # fourier
        Fourier_Approach="atomistic",
        # loop
        Loop_Modus=0,
        Loop_From=1,
        Loop_To=20,
        StructDataLoop=0,
        StructDataLoop_From=1,
        StructDataLoop_To=1,
        StructData_User_Selection=None,
        RotDataLoop=0,
        RotDataLoop_From=1,
        RotDataLoop_To=1,
        RotData_User_Selection=None,
        User_Selection=[1],
        # units
        XYZ_Unit_Factor=1,
        # micromagnetics
        Cell_Nuclear_SLD=8e14,
        Cell_Magnetization=486e3,
        Cuboid_Cell_Size=(2, 2, 2),
        # scattering
        Scattering_Volume_V=2.618e-24,
        # rotation
        RotMatConvention="zyz",
        RotMat_alpha=0.0,
        RotMat_beta=0.0,
        RotMat_gamma=0.0,
        # polarization
        Polarization=(0.0, 0.0, 1.0),
        # q / r
        Number_Of_q_Points=1000,
        Number_Of_theta_Points=1000,
        Number_Of_r_Points=1000,
        Number_Of_alpha_Points=1000,
        q_min=0.0,
        q_max=3.0,
        r_max=15.0,
        # angular spectrum
        k_max=10,
        Angular_Spec=0,
        # outputs
        enable_outputs: Iterable[str] = (),
    ):

        filename = Path(filename)
        enabled = set(enable_outputs)
        all_outputs = set(self.generate_all_outputs())

        unknown = enabled - all_outputs
        if unknown:
            raise ValueError(f"Unknown output keys: {unknown}")

        RotDataConvention = str(RotDataConvention).strip().lower()
        if RotDataConvention not in self.ROT_DATA_CONVENTIONS:
            supported = ", ".join(sorted(self.ROT_DATA_CONVENTIONS))
            raise ValueError(f"Unknown RotDataConvention: {RotDataConvention}. Supported conventions: {supported}")

        RotMatConvention = str(RotMatConvention).strip().lower()
        if RotMatConvention not in self.ROT_MAT_CONVENTIONS:
            supported = ", ".join(sorted(self.ROT_MAT_CONVENTIONS))
            raise ValueError(f"Unknown RotMatConvention: {RotMatConvention}. Supported conventions: {supported}")

        with open(filename, "w") as f:

            def W(key, val):
                f.write(f"{key} = {val};\n")

            # ---------------------------
            # foldernames
            # ---------------------------
            W("NucDataPath", NucDataPath)
            W("MagDataPath", MagDataPath)
            W("Xray_SLD_Path", Xray_SLD_Path)
            W("StructDataFilename", StructDataFilename)
            W("RotDataFilename", RotDataFilename)
            W("StructDataPath", StructDataPath)
            W("RotDataPath", RotDataPath)
            W("RotDataConvention", RotDataConvention)
            W("foldernameSANSData", foldernameSANSData)
            W("SANSData_Output_Format", SANSData_Output_Format)

            # ---------------------------
            # selection
            # ---------------------------
            W("NucData_activate", NucData_activate)
            W("MagData_activate", MagData_activate)
            W("Xray_SLD_activate", Xray_SLD_activate)
            W("StructData_activate", StructData_activate)
            W("RotData_activate", RotData_activate)
            W("FastLoad", FastLoad)
            W("NucData_ReplicationImport", NucData_ReplicationImport)
            W("NucData_NumberOfReplications", NucData_NumberOfReplications)
            W("MagData_ReplicationImport", MagData_ReplicationImport)
            W("MagData_NumberOfReplications", MagData_NumberOfReplications)
            W("Xray_SLD_ReplicationImport", Xray_SLD_ReplicationImport)
            W("Xray_SLD_NumberOfReplications", Xray_SLD_NumberOfReplications)
            W("Exclude_Zero_Moments", Exclude_Zero_Moments)

            # ---------------------------
            # fourier
            # ---------------------------
            W("Fourier_Approach", Fourier_Approach)

            # ---------------------------
            # loop
            # ---------------------------
            W("Loop_Modus", Loop_Modus)
            W("Loop_From", Loop_From)
            W("Loop_To", Loop_To)
            W("StructDataLoop", StructDataLoop)
            W("StructDataLoop_From", StructDataLoop_From)
            W("StructDataLoop_To", StructDataLoop_To)
            if StructData_User_Selection is not None:
                W("StructData_User_Selection", "{" + ", ".join(map(str, StructData_User_Selection)) + "}")
            W("RotDataLoop", RotDataLoop)
            W("RotDataLoop_From", RotDataLoop_From)
            W("RotDataLoop_To", RotDataLoop_To)
            if RotData_User_Selection is not None:
                W("RotData_User_Selection", "{" + ", ".join(map(str, RotData_User_Selection)) + "}")
            W("User_Selection", "{" + ", ".join(map(str, User_Selection)) + "}")

            # ---------------------------
            # units
            # ---------------------------
            W("XYZ_Unit_Factor", XYZ_Unit_Factor)

            # ---------------------------
            # micromagnetics
            # ---------------------------
            W("Cell_Nuclear_SLD", Cell_Nuclear_SLD)
            W("Cell_Magnetization", Cell_Magnetization)
            W("Cuboid_Cell_Size_x", Cuboid_Cell_Size[0])
            W("Cuboid_Cell_Size_y", Cuboid_Cell_Size[1])
            W("Cuboid_Cell_Size_z", Cuboid_Cell_Size[2])

            # ---------------------------
            # scattering
            # ---------------------------
            W("Scattering_Volume_V", Scattering_Volume_V)

            # ---------------------------
            # rotation
            # ---------------------------
            W("RotMatConvention", RotMatConvention)
            W("RotMat_alpha", RotMat_alpha)
            W("RotMat_beta", RotMat_beta)
            W("RotMat_gamma", RotMat_gamma)

            # ---------------------------
            # polarization
            # ---------------------------
            W("Polarization_x", Polarization[0])
            W("Polarization_y", Polarization[1])
            W("Polarization_z", Polarization[2])

            # ---------------------------
            # q / r
            # ---------------------------
            W("Number_Of_q_Points", Number_Of_q_Points)
            W("Number_Of_theta_Points", Number_Of_theta_Points)
            W("Number_Of_r_Points", Number_Of_r_Points)
            W("Number_Of_alpha_Points", Number_Of_alpha_Points)
            W("q_min", q_min)
            W("q_max", q_max)
            W("r_max", r_max)

            # ---------------------------
            # angular spectrum
            # ---------------------------
            W("k_max", k_max)
            W("Angular_Spec", Angular_Spec)

            # ---------------------------
            # outputs
            # ---------------------------
            for key in sorted(all_outputs):
                W(key, 1 if key in enabled else 0)

        return filename

    # ------------------------------------------------------------
    # Clear Config File
    # ------------------------------------------------------------

    def config_clear(self, config: str | Path, *, confirm: bool = False):
        """
        Delete a configuration file.
        If confirm=False, only deletes files ending in '.conf'.
        """
        config = Path(config)

        if not config.exists():
            return

        if not confirm and config.suffix != ".conf":
            raise ValueError("Refusing to delete non-.conf file without confirm=True")

        config.unlink()

    # ------------------------------------------------------------
    # EXECUTION
    # ------------------------------------------------------------

    def run(self, config: str | Path, *, check: bool = True):

        if not self.executable.exists():
            raise FileNotFoundError(f"Executable not found: {self.executable}")

        config = Path(config).resolve()

        return subprocess.run(
            [str(self.executable), str(config)],
            cwd=self.workdir,
            check=check,
        )
