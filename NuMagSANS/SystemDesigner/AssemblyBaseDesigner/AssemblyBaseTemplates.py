from math import isfinite, log1p, sqrt

from .AssemblyBase import assembly_base, constant, lognormal, normal
from .AssemblyBaseWriter import write_assembly_base_objects

SC_SPHERE_CRYSTAL_TEMPLATE = "sc_sphere_crystal"
SC_SPHERICAL_SHELL_CRYSTAL_TEMPLATE = "sc_spherical_shell_crystal"
SPINEL_SPHERE_CRYSTAL_TEMPLATE = "spinel_sphere_crystal"


def write_monodisperse_spherical_nanoparticle_base(
    R,
    a,
    atomtype,
    n_objects,
    output_dir,
    name="Monodisperse spherical nanoparticle base",
):
    """Generate and store a monodisperse spherical nanoparticle object base.

    This is the high-level template entry point. It hides the underlying
    ``sc_sphere_crystal`` template name from examples and user scripts.
    """

    assembly_base_data = assembly_base(
        ct_temps=SC_SPHERE_CRYSTAL_TEMPLATE,
        ct_temps_params=["a", "R", "atomtype"],
        param_dist_props={
            "a": constant(a),
            "R": constant(R),
            "atomtype": constant(atomtype),
        },
        name=name,
    )

    return write_assembly_base_objects(
        assembly_base_data,
        template_name=SC_SPHERE_CRYSTAL_TEMPLATE,
        n_objects=n_objects,
        output_dir=output_dir,
        seed=None,
    )


def write_gaussian_spherical_nanoparticle_base(
    R_mean,
    R_std,
    a,
    atomtype,
    n_objects,
    output_dir,
    seed=None,
    name="Gaussian spherical nanoparticle base",
):
    """Generate and store a Gaussian spherical nanoparticle object base.

    This is the high-level template entry point. It hides the underlying
    ``sc_sphere_crystal`` template name from examples and user scripts.
    """

    assembly_base_data = assembly_base(
        ct_temps=SC_SPHERE_CRYSTAL_TEMPLATE,
        ct_temps_params=["a", "R", "atomtype"],
        param_dist_props={
            "a": constant(a),
            "R": normal(mean=R_mean, sigma=R_std),
            "atomtype": constant(atomtype),
        },
        name=name,
    )

    return write_assembly_base_objects(
        assembly_base_data,
        template_name=SC_SPHERE_CRYSTAL_TEMPLATE,
        n_objects=n_objects,
        output_dir=output_dir,
        seed=seed,
    )


def write_spinel_sphere_base(
    R_mean,
    R_std,
    a,
    u,
    atomtype_A,
    atomtype_B,
    atomtype_O,
    n_objects,
    output_dir,
    seed=None,
    name="Lognormal spinel sphere base",
    *,
    b_vacancy_fraction=0.0,
    vacancy_seed=None,
):
    """Generate and store spherical spinel particles with lognormal radii.

    ``R_mean`` and ``R_std`` are the arithmetic mean and standard deviation
    of the radius in nm. Set ``R_std=0`` for a fixed radius.
    ``b_vacancy_fraction`` sets the fraction of octahedral sites to remove
    from each object using ``vacancy_seed``.
    """
    if not isfinite(R_mean) or R_mean <= 0:
        raise ValueError("R_mean must be finite and > 0.")
    if not isfinite(R_std) or R_std < 0:
        raise ValueError("R_std must be finite and >= 0.")

    sigma_log = sqrt(log1p((R_std / R_mean) ** 2))

    parameters = {
        "a": constant(a),
        "R": lognormal(mean=R_mean, sigma=sigma_log),
        "u": constant(u),
        "atomtype_A": constant(atomtype_A),
        "atomtype_B": constant(atomtype_B),
        "atomtype_O": constant(atomtype_O),
    }
    if b_vacancy_fraction != 0.0:
        parameters["b_vacancy_fraction"] = constant(b_vacancy_fraction)
        parameters["vacancy_seed"] = constant(vacancy_seed)

    assembly_base_data = assembly_base(
        ct_temps=SPINEL_SPHERE_CRYSTAL_TEMPLATE,
        ct_temps_params=list(parameters),
        param_dist_props=parameters,
        name=name,
    )

    return write_assembly_base_objects(
        assembly_base_data,
        template_name=SPINEL_SPHERE_CRYSTAL_TEMPLATE,
        n_objects=n_objects,
        output_dir=output_dir,
        seed=seed,
    )


def write_sars_cov2_model_base(
    R,
    thickness,
    a,
    atomtype,
    n_objects,
    output_dir,
    name="SARS_COV2_model",
    *,
    spike_atomtype=None,
    interior="empty",
):
    """Write identical objects for the schematic SARS_COV2_model demo.

    ``R``, ``thickness``, and ``a`` specify the outer radius, radial thickness,
    and lattice spacing in nm. ``atomtype`` labels the shell. Pass a separate
    ``spike_atomtype`` label to add schematic spike projections. Choose
    ``interior="helix"`` or ``interior="ellipsoid"`` to add ``n_proxy`` points.
    """
    parameters = {
        "a": constant(a),
        "R": constant(R),
        "thickness": constant(thickness),
        "atomtype": constant(atomtype),
    }
    if spike_atomtype is not None:
        parameters["spike_atomtype"] = constant(spike_atomtype)
    if interior != "empty":
        parameters["interior"] = constant(interior)
        parameters["interior_atomtype"] = constant("n_proxy")

    assembly_base_data = assembly_base(
        ct_temps=SC_SPHERICAL_SHELL_CRYSTAL_TEMPLATE,
        ct_temps_params=list(parameters),
        param_dist_props=parameters,
        name=name,
    )

    return write_assembly_base_objects(
        assembly_base_data,
        template_name=SC_SPHERICAL_SHELL_CRYSTAL_TEMPLATE,
        n_objects=n_objects,
        output_dir=output_dir,
        seed=None,
    )
