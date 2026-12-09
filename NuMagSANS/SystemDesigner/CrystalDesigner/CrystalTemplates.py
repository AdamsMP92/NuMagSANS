from itertools import product

import numpy as np

from .CrystalBase import crystal_base
from .CrystalOperator import crystal_centering, implicit_crystal_operator
from .CrystalRepeater import crystal_repeater


def sc_sphere_crystal(a, R, atomtype):
    """Create a spherical cut from a simple cubic one-atom lattice.

    This template is a convenience wrapper for a common construction pipeline:

        crystal base -> simple cubic repetition -> centering -> spherical cut

    It is intentionally small and explicit, so future templates can follow the
    same structure while changing only the base atoms, lattice vectors, or final
    geometric operation.

    Parameters
    ----------
    a : float
        Simple cubic lattice constant.
    R : float
        Radius of the spherical cut after centering the repeated crystal.
    atomtype : object
        Free-form atom type label for the one-atom base, for example ``"Fe"``.

    Returns
    -------
    dict
        Crystal dictionary containing the cut crystal positions, atom types,
        base mapping arrays, and lattice metadata.
    """
    # Simple cubic lattice directions.
    u1 = [1, 0, 0]
    u2 = [0, 1, 0]
    u3 = [0, 0, 1]

    # Build a one-atom crystal base. The atom type label is free-form and is not
    # chemically validated at this layer.
    base = crystal_base(
        x=0.0,
        y=0.0,
        z=0.0,
        atomtype=atomtype,
    )

    # Number of repetitions along x, y, and z before the spherical cut.
    N = 2 * np.ceil(R / a) + 1

    # Repeat the base in a simple cubic lattice.
    crystal = crystal_repeater(
        crystal_base=base,
        a1=a,
        a2=a,
        a3=a,
        N1=N,
        N2=N,
        N3=N,
        u1=u1,
        u2=u2,
        u3=u3,
    )

    # Center before cutting so the spherical shell is placed around the origin.
    crystal = crystal_centering(crystal)

    # Keep all atoms inside or on the spherical boundary:
    #     x**2 + y**2 + z**2 <= R**2
    crystal = implicit_crystal_operator(
        crystal,
        "x**2 + y**2 + z**2 - R**2",
        {"R": R},
    )

    return crystal


def _sample_spherical_lattice(a, radius, atomtype):
    """Select lattice positions inside the sampling sphere using array coordinates."""
    base = crystal_base(0.0, 0.0, 0.0, atomtype)
    half_width = int(np.ceil(radius / a))
    coordinates = a * np.arange(-half_width, half_width + 1, dtype=float)
    squared = coordinates**2
    n1, n2, n3 = np.nonzero(squared[:, None, None] + squared[None, :, None] + squared[None, None, :] <= radius**2)
    u1, u2, u3 = np.eye(3)
    return {
        **crystal_base(coordinates[n1], coordinates[n2], coordinates[n3], base["atomtype"]),
        "base_atom_index": np.zeros_like(n1),
        "n1": n1,
        "n2": n2,
        "n3": n3,
        "crystal_base": base,
        "a1": float(a),
        "a2": float(a),
        "a3": float(a),
        "N1": coordinates.size,
        "N2": coordinates.size,
        "N3": coordinates.size,
        "u1": u1,
        "u2": u2,
        "u3": u3,
    }


def _schematic_interior_mask(x, y, z, inner_radius, geometry):
    """Select sites in a synthetic cluster helix or an equal-volume ellipsoid."""
    cluster_count = 20
    cluster_radius = 0.08 * inner_radius
    if geometry == "ellipsoid":
        aspect_ratio = 1.6
        equatorial_radius = cluster_radius * np.cbrt(cluster_count / aspect_ratio)
        return x**2 + y**2 + (z / aspect_ratio) ** 2 <= equatorial_radius**2

    turns = 2
    helix_radius = 0.35 * inner_radius
    half_height = 0.55 * inner_radius
    fraction = (np.arange(cluster_count) + 0.5) / cluster_count
    angle = 2 * np.pi * turns * fraction
    centers = zip(helix_radius * np.cos(angle), helix_radius * np.sin(angle), half_height * (2 * fraction - 1))

    mask = np.zeros(x.size, dtype=bool)
    for cx, cy, cz in centers:
        mask |= (x - cx) ** 2 + (y - cy) ** 2 + (z - cz) ** 2 <= cluster_radius**2
    return mask


def sc_spherical_shell_crystal(
    a, R, thickness, atomtype, *, spike_atomtype=None, interior="empty", interior_atomtype="interior"
):
    """Cut a spherical shell from a simple cubic lattice.

    ``R`` is the outer radius, ``thickness`` is the radial thickness, and
    ``a`` is the lattice spacing in the same units. Supply ``spike_atomtype``
    to add schematic radial projections. Choose ``interior="helix"`` or
    ``interior="ellipsoid"`` to add sites labeled with ``interior_atomtype``.
    """
    if not np.isfinite(a) or a <= 0:
        raise ValueError("a must be finite and > 0.")
    if not np.isfinite(R) or R <= 0:
        raise ValueError("R must be finite and > 0.")
    if not 0 < thickness < R:
        raise ValueError("thickness must be > 0 and smaller than R.")
    if interior not in ("empty", "helix", "ellipsoid"):
        raise ValueError("interior must be 'empty', 'helix', or 'ellipsoid'.")

    # These rounded caps and stems are geometric display primitives.
    cap_center = 1.22 * R
    cap_radius = 0.12 * R
    sample_radius = R if spike_atomtype is None else cap_center + cap_radius
    crystal = _sample_spherical_lattice(a, sample_radius, atomtype)
    x, y, z = (crystal[axis] for axis in ("x", "y", "z"))
    radius_squared = x**2 + y**2 + z**2
    inner_radius = R - thickness
    keep = (inner_radius**2 <= radius_squared) & (radius_squared <= R**2)
    if not keep.any():
        raise ValueError("The shell contains no lattice points. Decrease a or increase thickness.")

    if spike_atomtype is not None:
        axes = np.eye(3)
        diagonals = np.asarray(list(product((-1, 1), repeat=3))) / np.sqrt(3)
        directions = np.vstack((axes, -axes, diagonals))
        spike_mask = np.zeros_like(keep)
        stem_start = R - thickness / 2
        stem_radius_squared = (0.075 * R) ** 2
        for dx, dy, dz in directions:
            axial = dx * x + dy * y + dz * z
            transverse_squared = radius_squared - axial**2
            stem = (stem_start <= axial) & (axial <= cap_center) & (transverse_squared <= stem_radius_squared)
            cap = transverse_squared + (axial - cap_center) ** 2 <= cap_radius**2
            spike_mask |= stem | cap

        if not (spike_mask & ~keep).any():
            raise ValueError("The projections contain no exterior lattice points. Decrease a.")
        crystal["atomtype"] = np.where(spike_mask, spike_atomtype, crystal["atomtype"])
        keep |= spike_mask

    if interior != "empty":
        cavity = radius_squared < inner_radius**2
        interior_mask = np.zeros_like(keep)
        interior_mask[cavity] = _schematic_interior_mask(x[cavity], y[cavity], z[cavity], inner_radius, interior)
        if not interior_mask.any():
            raise ValueError("The interior contains no lattice points. Decrease a.")
        crystal["atomtype"] = np.where(interior_mask, interior_atomtype, crystal["atomtype"])
        keep |= interior_mask

    return implicit_crystal_operator(
        crystal,
        "np.where(keep, 0, 1)",
        {"keep": keep},
        inplace=True,
    )


def sc_cylinder_crystal(a, R, h, atomtype):
    """Create a cylindrical cut from a simple cubic one-atom lattice.

    This template is a convenience wrapper for a common construction pipeline:

        crystal base -> simple cubic repetition -> centering -> cylindrical cut

    It is intentionally small and explicit, so future templates can follow the
    same structure while changing only the base atoms, lattice vectors, or final
    geometric operation.

    Parameters
    ----------
    a : float
        Simple cubic lattice constant.
    R : float
        Radius of the cylindrical cut after centering the repeated crystal.
    h : float
        height of the cylindrical cut after centering the repeated crystal.
    atomtype : object
        Free-form atom type label for the one-atom base, for example ``"Fe"``.

    Returns
    -------
    dict
        Crystal dictionary containing the cut crystal positions, atom types,
        base mapping arrays, and lattice metadata.
    """
    # Simple cubic lattice directions.
    u1 = [1, 0, 0]
    u2 = [0, 1, 0]
    u3 = [0, 0, 1]

    # Build a one-atom crystal base. The atom type label is free-form and is not
    # chemically validated at this layer.
    base = crystal_base(
        x=0.0,
        y=0.0,
        z=0.0,
        atomtype=atomtype,
    )

    # Number of repetitions along x, y, and z before the spherical cut.
    Nx = 2 * np.ceil(R / a) + 1
    Ny = 2 * np.ceil(R / a) + 1
    Nz = 2 * np.ceil(h / a) + 1

    # Repeat the base in a simple cubic lattice.
    crystal = crystal_repeater(
        crystal_base=base,
        a1=a,
        a2=a,
        a3=a,
        N1=Nx,
        N2=Ny,
        N3=Nz,
        u1=u1,
        u2=u2,
        u3=u3,
    )

    # Center before cutting so the spherical shell is placed around the origin.
    crystal = crystal_centering(crystal)

    # Keep all atoms inside or on the cylindrical boundary:
    #     x**2 + y**2 <= R**2
    crystal = implicit_crystal_operator(
        crystal,
        "x**2 + y**2 - R**2",
        {"R": R},
    )

    # Keep all atoms inside or on the cylindrical boundary:
    #    |z| <= h/2
    crystal = implicit_crystal_operator(
        crystal,
        "abs(z) - h/2",
        {"h": h},
    )

    return crystal


def spinel_sphere_crystal(a, R, u, atomtype_A, atomtype_B, atomtype_O, *, b_vacancy_fraction=0.0, vacancy_seed=None):
    """Create a spherical cut from a cubic spinel lattice.

    Space group: Fd-3m (No. 227), origin choice 2.

    The conventional unit cell contains:
        8 tetrahedral cation sites (8a)
        16 octahedral cation sites (16d)
        32 oxygen sites (32e)

    Parameters
    ----------
    a : float
        Cubic lattice constant.
    R : float
        Radius of the spherical cut.
    u : float
        Fractional oxygen position parameter.
    atomtype_A : object
        Atom type label for tetrahedral sites.
    atomtype_B : object
        Atom type label for octahedral sites.
    atomtype_O : object
        Atom type label for oxygen sites.
    b_vacancy_fraction : float, optional
        Fraction of octahedral cation sites to remove from the spherical cut.
        The requested vacancy count is rounded to the nearest integer.
    vacancy_seed : int, optional
        Random seed for selecting the B vacancies.

    Returns
    -------
    dict
        Crystal dictionary containing positions, atom types,
        base mapping arrays, and lattice metadata.
    """
    if not 0.0 <= b_vacancy_fraction <= 1.0:
        raise ValueError("b_vacancy_fraction must lie between 0 and 1.")

    # Cubic lattice directions.
    u1 = [1, 0, 0]
    u2 = [0, 1, 0]
    u3 = [0, 0, 1]

    # Face-centered cubic translations.
    translations = np.array(
        [
            [0.0, 0.0, 0.0],
            [0.0, 0.5, 0.5],
            [0.5, 0.0, 0.5],
            [0.5, 0.5, 0.0],
        ]
    )

    # Tetrahedral cation sites (8a).
    basis_A = np.array(
        [
            [1 / 8, 1 / 8, 1 / 8],
            [7 / 8, 7 / 8, 7 / 8],
        ]
    )

    # Octahedral cation sites (16d).
    basis_B = np.array(
        [
            [1 / 2, 1 / 2, 1 / 2],
            [1 / 2, 1 / 4, 1 / 4],
            [1 / 4, 1 / 2, 1 / 4],
            [1 / 4, 1 / 4, 1 / 2],
        ]
    )

    # Oxygen sites (32e).
    basis_O = np.array(
        [
            [u, u, u],
            [u, 1 / 4 - u, 1 / 4 - u],
            [1 / 4 - u, u, 1 / 4 - u],
            [1 / 4 - u, 1 / 4 - u, u],
            [-u, -u, -u],
            [-u, 1 / 4 + u, 1 / 4 + u],
            [1 / 4 + u, -u, 1 / 4 + u],
            [1 / 4 + u, 1 / 4 + u, -u],
        ]
    )

    # Generate fractional coordinates of the conventional unit cell.
    positions_A = (basis_A[:, None, :] + translations[None, :, :]).reshape(-1, 3) % 1.0

    positions_B = (basis_B[:, None, :] + translations[None, :, :]).reshape(-1, 3) % 1.0

    positions_O = (basis_O[:, None, :] + translations[None, :, :]).reshape(-1, 3) % 1.0

    # Convert fractional coordinates to Cartesian coordinates.
    positions = a * np.vstack(
        (
            positions_A,
            positions_B,
            positions_O,
        )
    )

    # Assign atom type labels.
    atomtypes = [atomtype_A] * len(positions_A) + [atomtype_B] * len(positions_B) + [atomtype_O] * len(positions_O)

    # Build the crystal base.
    base = crystal_base(
        x=positions[:, 0],
        y=positions[:, 1],
        z=positions[:, 2],
        atomtype=atomtypes,
    )

    # Number of repetitions along each lattice direction.
    N = 2 * np.ceil(R / a) + 1

    # Repeat the conventional unit cell.
    crystal = crystal_repeater(
        crystal_base=base,
        a1=a,
        a2=a,
        a3=a,
        N1=N,
        N2=N,
        N3=N,
        u1=u1,
        u2=u2,
        u3=u3,
    )

    # Center the crystal.
    crystal = crystal_centering(crystal)

    # Keep all atoms inside or on the spherical boundary.
    crystal = implicit_crystal_operator(
        crystal,
        "x**2 + y**2 + z**2 - R**2",
        {"R": R},
    )

    if b_vacancy_fraction:
        base_indices = crystal["base_atom_index"]
        b_start = len(positions_A)
        b_sites = np.flatnonzero((base_indices >= b_start) & (base_indices < b_start + len(positions_B)))
        count = round(b_vacancy_fraction * b_sites.size)
        vacant = np.random.default_rng(vacancy_seed).choice(b_sites, size=count, replace=False)
        keep = np.ones(base_indices.shape, dtype=bool)
        keep[vacant] = False
        crystal = implicit_crystal_operator(crystal, "np.where(keep, 0, 1)", {"keep": keep}, inplace=True)

    return crystal


CRYSTAL_TEMPLATE_REGISTRY = {
    "sc_sphere_crystal": sc_sphere_crystal,
    "sc_spherical_shell_crystal": sc_spherical_shell_crystal,
    "sc_cylinder_crystal": sc_cylinder_crystal,
    "spinel_sphere_crystal": spinel_sphere_crystal,
}


def get_crystal_template(template_name):
    """Return a crystal template function by name."""
    if template_name not in CRYSTAL_TEMPLATE_REGISTRY:
        raise KeyError(f"Unknown crystal template: {template_name}")

    return CRYSTAL_TEMPLATE_REGISTRY[template_name]
