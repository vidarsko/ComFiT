from typing import TYPE_CHECKING, Any, List, Tuple, Union

if TYPE_CHECKING:
    from comfit.core.base_system import BaseSystem

import numpy as np
import matplotlib.pyplot as plt

from comfit.tool.tool_add_spacing_2d import tool_add_spacing_2d


def plot_field_velocity_and_director_matplotlib(
        self: 'BaseSystem',
        field: np.ndarray,
        velocity: Union[List[np.ndarray], np.ndarray],
        director: Union[List[np.ndarray], np.ndarray],
        **kwargs: Any
        ) -> Tuple[plt.Figure, plt.Axes]:
    """Plot a field together with a velocity field and a director field in 2 dimensions using matplotlib.

    The velocity is shown as streamlines and the director as line segments.

    Parameters
    ----------
    field : np.ndarray
        The field to be plotted.
    velocity : list or np.ndarray
        The velocity to be plotted.
    director : list or np.ndarray
        The director to be plotted.
    kwargs : Any
        Keyword arguments for the plot, the same as for plot_field.
        See https://comfitlib.com/Plotting/ for a full list of keyword arguments.
        In addition, spacing is the number of grid points between the line segments (default 1).

    Returns
    -------
    Tuple[plt.Figure, plt.Axes]
        A tuple containing the figure and the axes.

    Raises
    ------
    Exception
        If the dimension is other than 2.
    """
    if self.dim != 2:
        raise Exception("This plotting function is currently only implemented in 2D.")

    spacing = kwargs.pop('spacing', 1)
    kwargs['plot_lib'] = 'matplotlib'

    fig, ax = self.plot_field(field, **kwargs)

    x = self.x.flatten()/self.a0
    y = self.y.flatten()/self.a0

    ax.streamplot(x, y, velocity[0].T, velocity[1].T, color='w')

    # The director has no direction, so it is drawn both ways from each point
    X, Y = np.meshgrid(x, y, indexing='ij')
    X, Y, U, V = tool_add_spacing_2d(X, Y, director[0], director[1], spacing)
    ax.quiver(X, Y, U, V, headwidth=0, scale=50)
    ax.quiver(X, Y, -U, -V, headwidth=0, scale=50)

    return fig, ax
