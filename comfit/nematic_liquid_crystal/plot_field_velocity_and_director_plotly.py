from typing import TYPE_CHECKING, Any, Dict, List, Tuple, Union

if TYPE_CHECKING:
    from comfit.core.base_system import BaseSystem

import numpy as np
import scipy as sp
import plotly.graph_objects as go
import plotly.figure_factory as ff

from comfit.tool.tool_add_spacing_2d import tool_add_spacing_2d


def plot_field_velocity_and_director_plotly(
        self: 'BaseSystem',
        field: np.ndarray,
        velocity: Union[List[np.ndarray], np.ndarray],
        director: Union[List[np.ndarray], np.ndarray],
        **kwargs: Any
        ) -> Tuple[go.Figure, Dict]:
    """Plot a field together with a velocity field and a director field in 2 dimensions using Plotly.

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
        In addition, spacing is the number of grid points between the line segments (default 5).

    Returns
    -------
    Tuple[go.Figure, Dict]
        A tuple containing the figure and the axes dictionary.

    Raises
    ------
    Exception
        If the dimension is other than 2.
    """
    if self.dim != 2:
        raise Exception("This plotting function is currently only implemented in 2D.")

    spacing = kwargs.pop('spacing', 5)
    kwargs['colormap'] = kwargs.get('colormap', 'Picnic')
    kwargs['vlim_symmetric'] = kwargs.get('vlim_symmetric', True)
    kwargs['plot_lib'] = 'plotly'

    fig, ax = self.plot_field(field, **kwargs)

    x = self.x.flatten()/self.a0
    y = self.y.flatten()/self.a0

    # Plot the velocity field. There are no streamlines if it is zero
    if np.any(velocity):
        # create_streamline needs the same number of points along both axes
        points = max(len(x), len(y))
        xs = np.linspace(x[0], x[-1], points)
        ys = np.linspace(y[0], y[-1], points)
        XYs = np.stack(np.meshgrid(xs, ys, indexing='ij'), axis=-1)
        ux, uy = [sp.interpolate.RegularGridInterpolator((x, y), np.real(u), bounds_error=False, fill_value=None)(XYs)
                  for u in velocity]

        streamlines = ff.create_streamline(x=xs, y=ys, u=ux.T, v=uy.T,
                                           arrow_scale=0.02*(x[-1] - x[0]), density=1).data[0]
        streamlines.update(line=dict(color='gray', width=1.5), hoverinfo='skip', showlegend=False,
                           xaxis=ax['xN'], yaxis=ax['yN'])
        fig.add_trace(streamlines)

    # Plot the director field as line segments, separated by nan
    X, Y = np.meshgrid(x, y, indexing='ij')
    X, Y, U, V = tool_add_spacing_2d(X, Y, director[0], director[1], spacing)
    half_length = 0.4*spacing*min(x[1] - x[0], y[1] - y[0])
    gap = np.full(X.shape, np.nan)

    fig.add_trace(go.Scatter(
        x=np.stack([X - half_length*U, X + half_length*U, gap], axis=-1).flatten(),
        y=np.stack([Y - half_length*V, Y + half_length*V, gap], axis=-1).flatten(),
        mode='lines',
        line=dict(color='black', width=1.5),
        customdata=np.repeat(np.stack([U.flatten(), V.flatten()], axis=-1), 3, axis=0),
        hovertemplate='nx: %{customdata[0]:.2e}<br>' +
                      'ny: %{customdata[1]:.2e}',
        name='',
        showlegend=False,
        xaxis=ax['xN'],
        yaxis=ax['yN']))

    return fig, ax
