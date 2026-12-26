from typing import Tuple

import numpy as np
from skimage.measure import marching_cubes


def tool_calc_isosurface(
        field: np.ndarray,
        value: float
        ) -> Tuple[np.ndarray, np.ndarray]:
    """Calculates the surface where a 3D field has a given value.

    marching_cubes calculates in single precision, and raises an error if there is no
    surface. That happens if the field is constant except for rounding errors, even if
    value is between its minimum and maximum.

    Parameters
    ----------
    field : np.ndarray
        3D array containing the field values.
    value : float
        The value of the field at the surface.

    Returns
    -------
    Tuple[np.ndarray, np.ndarray]
        The vertices, in units of the grid spacing, and the faces, as indices of the vertices.
        Both are empty if there is no surface.
    """
    no_surface = np.zeros((0, 3)), np.zeros((0, 3), dtype=int)

    field = np.asarray(field, dtype=np.float32)
    if not np.nanmin(field) <= value <= np.nanmax(field):
        return no_surface

    try:
        verts, faces, _, _ = marching_cubes(field, value)
    except RuntimeError:
        # No surface found
        return no_surface

    return verts, faces
