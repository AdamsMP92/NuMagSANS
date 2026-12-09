"""Workflows for spinel particles with prescribed atomic moments."""

from pathlib import Path
from tempfile import TemporaryDirectory

from ..AssemblyBase_Magnetization_Setter import write_atomistic_magnetization_data
from ..AssemblyBaseDesigner import write_spinel_sphere_base


def write_spinel_atomistic_system(
    output_dir,
    *,
    R_mean,
    a,
    u,
    moments_by_atomtype,
    R_std=0.0,
    atomtype_A="Fe_A",
    atomtype_B="Fe_B",
    atomtype_O="O",
    n_objects=1,
    seed=None,
    output_file="m_1.csv",
    b_vacancy_fraction=0.0,
    vacancy_seed=None,
):
    """Materialize spinel spheres and assign local atomic moments.

    ``R_mean`` and ``R_std`` are the radius mean and standard deviation in nm.
    ``b_vacancy_fraction`` sets the fraction of vacant octahedral sites.
    The moment rules use the atom labels of the generated spinel sites.
    Choose an output directory without existing ``Local_Objects`` or
    ``LocalMagData``. Both datasets are generated before either is published.
    """
    real_space_dir = Path(output_dir) / "RealSpaceData"
    objects_dir = real_space_dir / "Local_Objects"
    mag_dir = real_space_dir / "LocalMagData"
    for path in (objects_dir, mag_dir):
        if path.exists() or path.is_symlink():
            raise FileExistsError(f"Spinel output already exists at {path}. Choose a new output directory.")

    real_space_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".spinel-", dir=real_space_dir) as directory:
        object_summary = write_spinel_sphere_base(
            R_mean=R_mean,
            R_std=R_std,
            a=a,
            u=u,
            atomtype_A=atomtype_A,
            atomtype_B=atomtype_B,
            atomtype_O=atomtype_O,
            n_objects=n_objects,
            output_dir=directory,
            seed=seed,
            b_vacancy_fraction=b_vacancy_fraction,
            vacancy_seed=vacancy_seed,
        )
        magnetization_summary = write_atomistic_magnetization_data(
            assembly_dir=object_summary["objects_dir"],
            moments_by_atomtype=moments_by_atomtype,
            output_file=output_file,
        )

        staged_objects = Path(object_summary["objects_dir"])
        staged_objects.rename(objects_dir)
        try:
            Path(magnetization_summary["mag_dir"]).rename(mag_dir)
        except OSError:
            objects_dir.rename(staged_objects)
            raise

    object_summary["objects_dir"] = str(objects_dir)
    magnetization_summary["mag_dir"] = str(mag_dir)
    return {
        "output_dir": str(output_dir),
        "object_summary": object_summary,
        "magnetization_summary": magnetization_summary,
    }
