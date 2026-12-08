"""Workflows for spinel particles with prescribed atomic moments."""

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
    The returned summaries identify both the geometry and magnetic data paths.
    """
    object_summary = write_spinel_sphere_base(
        R_mean=R_mean,
        R_std=R_std,
        a=a,
        u=u,
        atomtype_A=atomtype_A,
        atomtype_B=atomtype_B,
        atomtype_O=atomtype_O,
        n_objects=n_objects,
        output_dir=output_dir,
        seed=seed,
        b_vacancy_fraction=b_vacancy_fraction,
        vacancy_seed=vacancy_seed,
    )
    magnetization_summary = write_atomistic_magnetization_data(
        assembly_dir=object_summary["objects_dir"],
        moments_by_atomtype=moments_by_atomtype,
        output_file=output_file,
    )
    return {
        "output_dir": str(output_dir),
        "object_summary": object_summary,
        "magnetization_summary": magnetization_summary,
    }
