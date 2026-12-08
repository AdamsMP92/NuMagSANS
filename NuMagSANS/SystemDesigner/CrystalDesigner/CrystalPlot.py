from itertools import cycle

import numpy as np


def set_equal_aspect_3d(ax, x, y, z):
    """Set equal visual scaling for all three axes in a 3D Matplotlib plot.

    Matplotlib's 3D axes do not automatically use the same scale for x, y, and
    z. This helper expands the smaller axis ranges to match the largest one and
    then requests an equal box aspect ratio.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        A 3D Matplotlib axis.
    x, y, z : array-like
        Coordinate arrays used to determine the axis limits.
    """
    x = np.asarray(x)
    y = np.asarray(y)
    z = np.asarray(z)

    x_center = 0.5 * (np.max(x) + np.min(x))
    y_center = 0.5 * (np.max(y) + np.min(y))
    z_center = 0.5 * (np.max(z) + np.min(z))

    max_range = max(
        np.max(x) - np.min(x),
        np.max(y) - np.min(y),
        np.max(z) - np.min(z),
    )
    half_range = 0.5 * max_range

    ax.set_xlim(x_center - half_range, x_center + half_range)
    ax.set_ylim(y_center - half_range, y_center + half_range)
    ax.set_zlim(z_center - half_range, z_center + half_range)
    ax.set_box_aspect((1, 1, 1))


def _atomtype_label(crystal):
    """Create a compact legend label from the atom types in a crystal."""
    if "atomtype" not in crystal:
        return "atoms"

    atomtypes = np.unique(crystal["atomtype"])
    if len(atomtypes) == 1:
        return str(atomtypes[0])

    return "mixed atom types"


def scatter_plot_crystal(crystal, title, *, clip=False, clip_origin=None):
    """Plot crystal positions by atom type with an optional clipping plane.

    With ``clip=True``, a supplied ``clip_origin`` sets the starting plane
    origin and aligns the initial view with the clipping axis.
    """
    import pyvista as pv
    from pyvista.plotting.colors import get_default_cycler

    positions = np.column_stack((crystal["x"], crystal["y"], crystal["z"]))
    labels = np.asarray(crystal["atomtype"])
    atomtypes, type_indices = np.unique(labels, return_inverse=True)
    palette = get_default_cycler().by_key()["color"]
    legend = [[str(atomtype), color] for atomtype, color in zip(atomtypes, cycle(palette))]
    rgb = np.asarray([pv.Color(color).int_rgb for _, color in legend], dtype=np.uint8)

    cloud = pv.PolyData(positions)
    cloud.point_data["atomtype"] = labels.astype(str)
    cloud.point_data["atomtype_rgb"] = rgb[type_indices]

    plotter = pv.Plotter()
    point_style = {
        "style": "points",
        "scalars": "atomtype_rgb",
        "rgb": True,
        "render_points_as_spheres": True,
        "point_size": 10,
        "show_scalar_bar": False,
    }
    if clip:
        plotter.add_mesh_clip_plane(cloud, normal="x", invert=True, origin=clip_origin, **point_style)
        if clip_origin is not None:
            plotter.view_yz(render=False)
    else:
        plotter.add_mesh(cloud, **point_style)

    plotter.add_title(title)
    plotter.add_axes()
    plotter.add_legend(legend)
    plotter.show_grid(bounds=cloud.bounds)
    plotter.enable_parallel_projection()
    plotter.show()
