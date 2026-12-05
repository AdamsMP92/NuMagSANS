import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv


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


def scatter_plot_crystal(crystal, title):
    """Plot crystal positions with individual colors for each atom type."""
    import pyvista as pv

    positions = np.column_stack((
        crystal["x"],
        crystal["y"],
        crystal["z"],
    ))

    atomtypes = np.asarray(crystal["atomtype"])

    plotter = pv.Plotter()
    plotter.set_color_cycler("default")

    for atomtype in np.unique(atomtypes):
        mask = atomtypes == atomtype

        plotter.add_points(
            positions[mask],
            render_points_as_spheres=True,
            point_size=10,
            label=str(atomtype),
        )

    plotter.add_title(title)
    plotter.add_axes()
    plotter.add_legend()
    plotter.show_grid()
    plotter.enable_parallel_projection()
    plotter.show()