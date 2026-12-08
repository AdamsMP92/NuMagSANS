"""Assign atomic magnetic moments in local crystal coordinates."""

import numpy as np


def _site_values(value, coordinates, description):
    values = value(*coordinates) if callable(value) else value
    if np.iscomplexobj(values):
        raise ValueError(f"{description} must be real.")
    try:
        values = np.broadcast_to(np.asarray(values, dtype=float), coordinates[0].shape)
    except (TypeError, ValueError) as error:
        raise ValueError(f"{description} must be a scalar or one value per site.") from error
    if not np.all(np.isfinite(values)):
        raise ValueError(f"{description} must be finite.")
    return values


def evaluate_atomic_moments(x, y, z, atomtypes, moments_by_atomtype):
    """Return Cartesian atomic moments in Bohr magnetons in site order.

    Each atom-type rule supplies ``magnitude`` and optionally ``theta`` and
    ``phi``, which default to zero. ``theta`` is measured from +z and ``phi``
    from +x towards +y in the xy-plane. Both angles are in radians.

    Values can be scalars, arrays in site order for their atom type, or
    vectorized callables ``f(x, y, z)`` evaluated on the local coordinates
    of that atom type. The result has shape ``(n_sites, 3)``.
    """
    coordinates = tuple(np.asarray(axis, dtype=float) for axis in (x, y, z))
    labels = np.asarray(atomtypes, dtype=str)
    if labels.ndim != 1 or any(axis.shape != labels.shape for axis in coordinates):
        raise ValueError("Coordinates and atom types must be one-dimensional arrays of equal length.")
    if not all(np.all(np.isfinite(axis)) for axis in coordinates):
        raise ValueError("Local atomic coordinates must be finite.")

    moments = np.empty((len(labels), 3), dtype=float)
    for atomtype in np.unique(labels):
        atomtype = str(atomtype)
        rule = moments_by_atomtype.get(atomtype)
        if rule is None or "magnitude" not in rule:
            raise ValueError(f"Atom type {atomtype!r} requires a moment rule with a magnitude.")

        sites = labels == atomtype
        local = tuple(axis[sites] for axis in coordinates)
        magnitude = _site_values(rule["magnitude"], local, f"Magnitude for {atomtype!r}")
        if np.any(magnitude < 0):
            raise ValueError(f"Magnitude for {atomtype!r} must be nonnegative.")
        theta = _site_values(rule.get("theta", 0.0), local, f"Theta for {atomtype!r}")
        phi = _site_values(rule.get("phi", 0.0), local, f"Phi for {atomtype!r}")

        transverse = magnitude * np.sin(theta)
        moments[sites, 0] = transverse * np.cos(phi)
        moments[sites, 1] = transverse * np.sin(phi)
        moments[sites, 2] = magnitude * np.cos(theta)

    return moments
