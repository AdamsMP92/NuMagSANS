"""Materialize local magnetic vector-field data for assembly-base objects."""

import csv
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from .AtomicMoments import evaluate_atomic_moments
from .MagnetizationBase import sample_field_params
from .VectorFieldModels.SphericalVectorFieldLib import unit_field

SPHERICAL_VECTOR_FIELD_TEMPLATE = "spherical_unit_field"


def _object_sort_key(path):
    """Sort Object_1, Object_2, ... by their numeric suffix."""
    try:
        return int(path.name.split("_")[-1])
    except ValueError:
        return path.name


def _parse_value(value):
    """Convert metadata strings to int or float when possible."""
    try:
        integer = int(value)
    except ValueError:
        integer = None
    else:
        if str(integer) == value:
            return integer

    try:
        return float(value)
    except ValueError:
        return value


def _resolve_objects_dir(assembly_dir):
    """Return the Local_Objects directory for a materialized assembly base."""
    assembly_dir = Path(assembly_dir)

    if assembly_dir.name == "Local_Objects":
        return assembly_dir

    objects_dir = assembly_dir / "RealSpaceData" / "Local_Objects"
    if objects_dir.exists():
        return objects_dir

    raise FileNotFoundError(f"Could not find RealSpaceData/Local_Objects in {assembly_dir}.")


def _list_local_objects(objects_dir):
    object_dirs = sorted(objects_dir.glob("Object_*"), key=_object_sort_key)
    if not object_dirs:
        raise ValueError(f"No Object_* directories found in {objects_dir}.")
    return object_dirs


def _read_object_metadata(object_dir):
    """Read one Object_i/meta.csv file."""
    meta_path = Path(object_dir) / "meta.csv"
    if not meta_path.exists():
        raise FileNotFoundError(f"Missing metadata file: {meta_path}")

    metadata = {}
    with open(meta_path, newline="") as file:
        reader = csv.DictReader(file)
        for row in reader:
            metadata[row["key"]] = _parse_value(row["value"])

    return metadata


def _read_positions(object_dir):
    """Read local object coordinates from pos.csv."""
    pos_path = Path(object_dir) / "pos.csv"
    if not pos_path.exists():
        raise FileNotFoundError(f"Missing position file: {pos_path}")

    positions = np.loadtxt(pos_path, delimiter=",", skiprows=1, ndmin=2)
    if positions.shape[1] != 3:
        raise ValueError(f"Expected three coordinate columns in {pos_path}.")

    return positions[:, 0], positions[:, 1], positions[:, 2]


def _read_atomtypes(object_dir, n_sites):
    path = object_dir / "atomtype.csv"
    labels = [None] * n_sites
    with path.open(newline="") as file:
        reader = csv.DictReader(file)
        if not {"atom_index", "atomtype"}.issubset(reader.fieldnames or ()):
            raise ValueError(f"Expected atom_index and atomtype columns in {path}.")
        for row in reader:
            try:
                index = int(row["atom_index"])
            except (TypeError, ValueError) as error:
                raise ValueError(f"Invalid atom_index in {path} at row {reader.line_num}.") from error
            if not 0 <= index < n_sites or labels[index] is not None:
                raise ValueError(f"Duplicate or out-of-range atom_index {index} in {path}.")
            if row["atomtype"] is None:
                raise ValueError(f"Missing atomtype for index {index} in {path}.")
            labels[index] = row["atomtype"]
    if any(label is None for label in labels):
        raise ValueError(f"Expected one atom type per position in {path}.")
    return labels


def _write_magnetization_file(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savetxt(path, data, fmt="%.12g", delimiter=" ")


def _field_params_for_object(sampled_params, index):
    """Collect one object's sampled field parameters."""
    params = {}
    for name, values in sampled_params.items():
        array = np.asarray(values)
        if array.ndim == 0:
            value = array.item()
        else:
            value = array[index]
            if hasattr(value, "item"):
                value = value.item()
        params[name] = value
    return params


def _diameter_from_metadata(metadata):
    """Infer spherical field diameter from object metadata."""
    if "template_param.D" in metadata:
        return float(metadata["template_param.D"])

    if "template_param.R" in metadata:
        return 2.0 * float(metadata["template_param.R"])

    raise KeyError("Could not infer diameter. Expected template_param.R or template_param.D in object metadata.")


def write_spherical_magnetization_data(
    assembly_dir,
    magnetization_base_data,
    field_template_name=SPHERICAL_VECTOR_FIELD_TEMPLATE,
    output_file="m_1.csv",
    seed=None,
):
    """Write local spherical magnetic vector-field data for each object.

    The function reads materialized local objects from
    ``assembly_dir/RealSpaceData/Local_Objects`` and writes magnetic data to
    ``assembly_dir/RealSpaceData/LocalMagData/Object_i/output_file``. The output
    files contain no header and use spaces as separators.

    Parameters
    ----------
    assembly_dir : str or pathlib.Path
        Existing assembly directory containing ``RealSpaceData/Local_Objects``.
    magnetization_base_data : dict
        Magnetization base created by ``magnetization_base`` or a high-level
        magnetization template.
    field_template_name : str, optional
        Field template to sample. Currently only ``"spherical_unit_field"`` is
        materialized by this writer.
    output_file : str, optional
        File name written inside each ``MagData/Object_i`` directory.
    seed : int, optional
        Random seed for sampled field parameters.

    Returns
    -------
    dict
        Summary containing output path, object count, and sampled field
        parameters.
    """
    if field_template_name != SPHERICAL_VECTOR_FIELD_TEMPLATE:
        raise ValueError(
            f"write_spherical_magnetization_data currently supports only {SPHERICAL_VECTOR_FIELD_TEMPLATE!r}."
        )

    assembly_dir = Path(assembly_dir)
    objects_dir = _resolve_objects_dir(assembly_dir)
    object_dirs = _list_local_objects(objects_dir)

    mag_dir = assembly_dir / "RealSpaceData" / "LocalMagData"
    mag_dir.mkdir(parents=True, exist_ok=True)

    sampled_params = sample_field_params(
        magnetization_base_data,
        field_template_name=field_template_name,
        size=len(object_dirs),
        seed=seed,
    )

    for index, object_dir in enumerate(object_dirs):
        metadata = _read_object_metadata(object_dir)
        x, y, z = _read_positions(object_dir)
        diameter = _diameter_from_metadata(metadata)
        field_params = _field_params_for_object(sampled_params, index)

        mx, my, mz = unit_field(x, y, z, diameter, field_params)
        output_data = np.column_stack((x, y, z, mx, my, mz))

        _write_magnetization_file(mag_dir / object_dir.name / output_file, output_data)

    return {
        "mag_dir": str(mag_dir),
        "field_template_name": field_template_name,
        "output_file": output_file,
        "n_objects": len(object_dirs),
        "sampled_params": sampled_params,
    }


def write_atomistic_magnetization_data(assembly_dir, moments_by_atomtype, output_file="m_1.csv"):
    """Write ``x y z mx my mz`` files for the backend's atomistic mode.

    Read positions and labels from a materialized assembly base and evaluate
    the rules in ``moments_by_atomtype`` with :func:`evaluate_atomic_moments`.
    The output directory is ``RealSpaceData/LocalMagData`` alongside
    ``Local_Objects``. Use the returned ``mag_dir`` as ``MagDataPath`` with
    ``Fourier_Approach="atomistic"``.
    """
    output_file = Path(output_file)
    if output_file.parent != Path(".") or output_file.name in {"", ".."}:
        raise ValueError("output_file must be a file name inside each magnetic object directory.")

    objects_dir = _resolve_objects_dir(assembly_dir)
    object_dirs = _list_local_objects(objects_dir)
    mag_dir = objects_dir.parent / "LocalMagData"

    # Evaluate all objects before replacing any existing magnetic data.
    with TemporaryDirectory(prefix=".atomistic-", dir=objects_dir.parent) as directory:
        staging_dir = Path(directory)
        for object_dir in object_dirs:
            x, y, z = _read_positions(object_dir)
            labels = _read_atomtypes(object_dir, len(x))
            moments = evaluate_atomic_moments(x, y, z, labels, moments_by_atomtype)
            _write_magnetization_file(staging_dir / object_dir.name / output_file, np.column_stack((x, y, z, moments)))

        for object_dir in object_dirs:
            relative_path = Path(object_dir.name) / output_file
            destination = mag_dir / relative_path
            destination.parent.mkdir(parents=True, exist_ok=True)
            (staging_dir / relative_path).replace(destination)

    return {"mag_dir": str(mag_dir), "output_file": output_file.name, "n_objects": len(object_dirs)}
