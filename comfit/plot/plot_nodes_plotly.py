from typing import TYPE_CHECKING, Any, List, Dict, Tuple

if TYPE_CHECKING:
    from comfit.core.base_system import BaseSystem

import numpy as np

import plotly.graph_objects as go
import plotly.figure_factory as ff

from comfit.tool import (
    tool_set_plot_axis_properties_plotly,
    tool_plotly_define_2d_plot_ax,
    tool_plotly_define_3d_plot_ax,
    tool_extract_node_arrays
)

def _add_node_arrows(
        fig: go.Figure,
        ax: dict,
        positions: np.ndarray,
        vectors: np.ndarray,
        arrow_length: float,
        color: str,
        name: str
        ) -> None:
    """Add an arrow at each node of a 3D plot.

    The arrows are drawn with lines rather than cones, since plotly scales the cones by the extent
    of the data and the spacing between them.

    Parameters
    ----------
    fig : go.Figure
        The figure to add the arrows to.
    ax : dict
        The axes dictionary.
    positions : np.ndarray
        The positions of the nodes, with shape (number of nodes, 3).
    vectors : np.ndarray
        The vectors to show, with shape (number of nodes, 3).
    arrow_length : float
        The length of the arrow of the longest vector.
    color : str
        The color of the arrows.
    name : str
        The name of the vectors, shown in the hover text.

    Returns
    -------
    None
        Adds a trace to the figure.
    """
    lengths = np.linalg.norm(vectors, axis=1)
    max_length = np.nanmax(lengths, initial=0)

    points = []
    texts = []
    gap = np.full(3, np.nan) # Lifts the pen
    for position, vector, length in zip(positions, vectors, lengths):
        # A vector of zero length has no direction (nor does one that is nan)
        if not length > 0:
            continue

        arrow = arrow_length*vector/max_length
        tip = position + arrow
        points += [position, tip, gap]

        # Two unit vectors perpendicular to the arrow, for the four lines of the arrowhead
        direction = vector/length
        normal1 = np.cross(direction, np.eye(3)[np.argmin(np.abs(direction))])
        normal1 = normal1/np.linalg.norm(normal1)
        normal2 = np.cross(direction, normal1)
        for normal in [normal1, -normal1, normal2, -normal2]:
            points += [tip, tip - 0.3*arrow + 0.12*np.linalg.norm(arrow)*normal, gap]

        texts += [f'{name}: ({vector[0]:.2f}, {vector[1]:.2f}, {vector[2]:.2f})']*15

    if not points:
        return

    points = np.array(points)
    fig.add_trace(go.Scatter3d(x=points[:, 0],
                               y=points[:, 1],
                               z=points[:, 2],
                               mode='lines',
                               line=dict(width=5, color=color),
                               name=name,
                               text=texts,
                               hoverinfo='text',
                               showlegend=False,
                               scene=ax['sceneN']))

def plot_nodes_plotly(
    self: 'BaseSystem',
    nodes: List[Dict],
    **kwargs: Any
) -> Tuple[go.Figure, Dict]:
    """Plot the nodes in the system.

    Parameters
    ----------
    self : BaseSystem
        A BaseSystem (or derived) instance.
    nodes : List[Dict]
        A list of dictionaries representing nodes. Each dictionary must contain:
            - 'position': The position of the node in the defect density array
        Optional keys:
            - 'velocity': The velocity of the node
            - 'charge': The charge of the node
            - 'tangent_vector': The tangent of the node (3D only)
            - 'Burgers_vector': The Burgers vector of the node (for dislocations)
    kwargs : Any
        Keyword arguments for the plot. See https://comfitlib.com/Plotting/
        for a full list of keyword arguments.

    Returns
    -------
    Tuple[go.Figure, Dict]
        The figure object and axes dictionary containing the plot configuration.
    """

    # Check if an axis object is provided
    fig = kwargs.get('fig', go.Figure())
    ax = kwargs.get('ax', {'row': 1, 'col': 1, 'nrows': 1, 'ncols': 1})

    # Check if there are nodes to be plotted
    if not nodes:
        return fig, ax

    # Extract node arrays
    node_arrays = tool_extract_node_arrays(self, nodes)

    if self.dim == 2:

        ax = tool_plotly_define_2d_plot_ax(fig, ax)

        if node_arrays['charge_given']:
            if len(node_arrays['x_coordinates_negative']) > 0:
                fig.add_trace(go.Scatter(x=np.array(node_arrays['x_coordinates_negative'])/self.a0, 
                                        y=np.array(node_arrays['y_coordinates_negative'])/self.a0, 
                                        mode='markers', 
                                        marker=dict(symbol='star', color='blue'),
                                        showlegend=False,
                                        xaxis=ax['xN'],
                                        yaxis=ax['yN']))

            if len(node_arrays['x_coordinates_positive']) > 0:
                fig.add_trace(go.Scatter(x=np.array(node_arrays['x_coordinates_positive'])/self.a0, 
                                        y=np.array(node_arrays['y_coordinates_positive'])/self.a0, 
                                        mode='markers', 
                                        marker=dict(symbol='cross', color='red'),
                                        showlegend=False, 
                                        xaxis=ax['xN'],
                                        yaxis=ax['yN']))
        
        else: # If no charge is provided, plot all nodes as positive
            fig.add_trace(go.Scatter(x=np.array(node_arrays['x_coordinates'])/self.a0, 
                                    y=np.array(node_arrays['y_coordinates'])/self.a0, 
                                    mode='markers', 
                                    marker=dict(symbol='circle', color='black'),
                                    showlegend=False,
                                    xaxis=ax['xN'],
                                    yaxis=ax['yN']))
        
        # Velocities
        if node_arrays['velocity_given']:
            
            vx = np.array(node_arrays['velocity_x_coordinates'])
            vy = np.array(node_arrays['velocity_y_coordinates'])

            velocity_scale = 0.1*min(self.size_x, self.size_y)/self.a0

            vnorm = np.sqrt(np.max(vx**2 + vy**2))
                
            vx = velocity_scale*vx/vnorm
            vy = velocity_scale*vy/vnorm

            fig1 = ff.create_quiver(x=np.array(node_arrays['x_coordinates'])/self.a0, 
                                    y=np.array(node_arrays['y_coordinates'])/self.a0, 
                                    u=vx, 
                                    v=vy, 
                                    line=dict(width=1, color='black'),
                                    scale=1,
                                    showlegend=False,
                                    xaxis=ax['xN'],
                                    yaxis=ax['yN'])
                
            fig.add_traces(data=fig1.data)

        # Burgers vectors
        if node_arrays['Burgers_vector_given']:

            bvx = np.array(node_arrays['Burgers_vector_x_coordinates'])
            bvy = np.array(node_arrays['Burgers_vector_y_coordinates'])

            Burgers_vector_scale = 0.1*min(self.size_x, self.size_y)/self.a0

            bnorm = np.sqrt(np.max(bvx**2 + bvy**2))
                
            bvx = Burgers_vector_scale*bvx/bnorm
            bvy = Burgers_vector_scale*bvy/bnorm

            fig1 = ff.create_quiver(x=np.array(node_arrays['x_coordinates'])/self.a0, 
                                    y=np.array(node_arrays['y_coordinates'])/self.a0, 
                                    u=bvx, 
                                    v=bvy, 
                                    line=dict(width=1, color='red'),
                                    scale=1,
                                    showlegend=False,
                                    xaxis=ax['xN'],
                                    yaxis=ax['yN'])
                
            fig.add_traces(data=fig1.data)

    elif self.dim == 3:

        ax = tool_plotly_define_3d_plot_ax(fig, ax)

        positions = np.stack([np.array(node_arrays[f'{axis}_coordinates'])/self.a0 for axis in 'xyz'], axis=-1)

        fig.add_trace(go.Scatter3d(x=positions[:, 0],
                                   y=positions[:, 1],
                                   z=positions[:, 2],
                                   mode='markers',
                                   marker=dict(size=4, color='black'),
                                   name='node',
                                   showlegend=False,
                                   scene=ax['sceneN']))

        arrow_length = 0.1*min(self.size_x, self.size_y, self.size_z)/self.a0

        for vector, color in [('tangent_vector', 'blue'),
                              ('velocity', 'green'),
                              ('Burgers_vector', 'red'),
                              ('rotation_vector', 'black')]:
            if node_arrays[f'{vector}_given']:
                vectors = np.stack([np.array(node_arrays[f'{vector}_{axis}_coordinates']) for axis in 'xyz'], axis=-1)
                _add_node_arrows(fig, ax, positions, vectors, arrow_length, color, vector.replace('_', ' '))

    kwargs['fig'] = fig
    kwargs['ax'] = ax
    tool_set_plot_axis_properties_plotly(self, **kwargs)

    return fig, ax
