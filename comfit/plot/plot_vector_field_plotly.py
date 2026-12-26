from typing import TYPE_CHECKING, Any, Tuple, Union, List

if TYPE_CHECKING:
    from comfit.core.base_system import BaseSystem

# Standard library imports
from typing import Optional, Union

# Third-party imports
import numpy as np
import plotly.graph_objects as go

# Local imports
from comfit.tool.tool_set_plot_axis_properties_plotly import tool_set_plot_axis_properties_plotly
from comfit.tool import (
    tool_complete_field,
    tool_add_spacing_2d,
    tool_add_spacing_3d,
    tool_plotly_define_2d_plot_ax,
    tool_plotly_define_3d_plot_ax,
    tool_plotly_colorbar
)

def _remove_nan_arrows(*arrays: np.ndarray) -> Tuple[np.ndarray, ...]:
    """Remove the arrows that have a nan component.

    Parameters
    ----------
    *arrays : np.ndarray
        The coordinates and components of the arrows, all of the same shape.

    Returns
    -------
    Tuple[np.ndarray, ...]
        The flattened arrays, without the arrows that have a nan component.
    """
    valid = ~np.any([np.isnan(array) for array in arrays], axis=0)
    return tuple(array[valid] for array in arrays)

def _add_arrows(fig, ax, X, Y, Z, U, V, W, vx_scale, vy_scale, vz_scale, colormap_object, sizeref):
    """Add arrows colored by their length to a 3D plot.

    Parameters
    ----------
    fig : go.Figure
        The figure to add the arrows to.
    ax : dict
        The axes dictionary, with the color limits 'vmin' and 'vmax'.
    X, Y, Z : np.ndarray
        The positions of the arrows.
    U, V, W : np.ndarray
        The components of the vectors, shown in the hover text.
    vx_scale, vy_scale, vz_scale : float
        Factors multiplying the components of the drawn arrows.
    colormap_object : Any
        The plotly colorscale.
    sizeref : float
        The size of the arrows relative to the spacing between them.

    Returns
    -------
    None
        Adds a trace to the figure.
    """
    lengths = np.sqrt(U**2 + V**2 + W**2)
    fig.add_trace(go.Cone(x=X.flatten(),
                            y=Y.flatten(),
                            z=Z.flatten(),
                            u=vx_scale*U.flatten(),
                            v=vy_scale*V.flatten(),
                            w=vz_scale*W.flatten(),
                            colorscale=colormap_object,
                            cmin=ax['vmin'],
                            cmax=ax['vmax'],
                            sizemode='scaled',
                            sizeref=sizeref,
                            showscale=False,
                            scene=ax['sceneN'],
                            hovertemplate='<b>x:</b> %{x:.1f} a₀ <br>' +
                                        '<b>y:</b> %{y:.1f} a₀ <br>' +
                                        '<b>ux:</b> %{customdata[0]:.2f} <br>' +
                                        '<b>uy:</b> %{customdata[1]:.2f} <br>' +
                                        '<b>uz:</b> %{customdata[2]:.2f} <br>' +
                                        '<b>|u|:</b> %{customdata[3]:.2f}<extra></extra>',
                            customdata=np.stack((U.flatten(), V.flatten(), W.flatten(), lengths.flatten()), axis=-1)))

def _add_invisible_corners(fig, ax, xlim, ylim, zlim):
    """Add invisible points that give the data an extent along each axis of a 3D plot.

    Plotly scales the components of the arrows by the extent of the data along each axis,
    which fails when all the arrows are on a line or in a plane.

    Parameters
    ----------
    fig : go.Figure
        The figure to add the points to.
    ax : dict
        The axes dictionary.
    xlim, ylim, zlim : list
        The first and last value along each axis.

    Returns
    -------
    None
        Adds a trace to the figure.
    """
    fig.add_trace(go.Scatter3d(x=xlim,
                            y=ylim,
                            z=zlim,
                            mode='markers',
                            marker=dict(opacity=0),
                            hoverinfo='skip',
                            showlegend=False,
                            scene=ax['sceneN']))

def plot_vector_field_plotly(
        self: 'BaseSystem',
        vector_field: Union[np.ndarray, List],
        **kwargs: Any
        ) -> Tuple[go.Figure, dict]:
    """Plot the vector field using Plotly.

    Parameters
    ----------
    self : BaseSystem
        A BaseSystem (or derived) instance.
    vector_field : np.ndarray
        Array containing the vector field components. Shape depends on dimensionality.
    kwargs : Any
        spacing : int, optional. The spacing for the quiver plot. Defaults to max(self.xRes//20, 1).
        Additional keyword arguments for plot customization, see https://comfitlib.com/Plotting/

    Returns
    -------
    Tuple[go.Figure, dict]
        The figure containing the plot and the axes dictionary containing plot properties.

    Raises
    ------
    Exception
        If an invalid field is provided to the plot_vector_field function.
    """

    spacing = kwargs.get('spacing', max(self.xRes//20,1))

    vector_field, fig, ax, kwargs = self.plot_prepare(vector_field, field_type = 'vector', **kwargs)


    # Extract coordinates
    x = kwargs.get('x', self.x/self.a0).flatten()
    dx = x[1] - x[0]
    xmin = x[0]
    xmax = x[-1]+dx
    
    if self.dim > 1:
        y = kwargs.get('y', self.y/self.a0).flatten()
        dy = y[1] - y[0]
        ymin = y[0]
        ymax = y[-1]+dy

    if self.dim > 2:
        z = kwargs.get('z', self.z/self.a0).flatten()
        dz = z[1] - z[0]
        zmin = z[0]
        zmax = z[-1]+dz

    ###############################################################
    ########### DIMENSION: 1 - VECTOR-DIMENSION: 1 ################
    ###############################################################
        
    if self.dim == 1 and vector_field.shape == (1,self.xRes):

        kwargs['colorbar'] = False
        ax = tool_plotly_define_2d_plot_ax(fig, ax)
        
        X, Y = np.meshgrid(x, np.array([0]), indexing='ij')
        
        U = np.zeros(X.shape)
        V = np.zeros(X.shape)

        V[:,0] = vector_field[0]

        X,Y,U,V = tool_add_spacing_2d(X,Y,U,V,spacing)
        
        fig, ax = self.plot_field(vector_field[0], **kwargs)

        
    ###############################################################
    ######### DIMENSION: 1 - VECTOR-DIMENSION: 2 AND 3 ############
    ###############################################################

    elif self.dim == 1 and vector_field.shape in [(2,self.xRes), (3,self.xRes)]:

        ax = tool_plotly_define_3d_plot_ax(fig, ax)

        X, Y, Z = np.meshgrid(x, np.array([0]), np.array([0]), indexing='ij')

        U = np.zeros(X.shape)
        V = np.zeros(X.shape)
        W = np.zeros(X.shape)

        # A vector field with two components is plotted in the yz-plane
        if vector_field.shape[0] == 2:
            V[:,0,0] = vector_field[0]
            W[:,0,0] = vector_field[1]
        else:
            U[:,0,0] = vector_field[0]
            V[:,0,0] = vector_field[1]
            W[:,0,0] = vector_field[2]

        X,Y,Z,U,V,W = tool_add_spacing_3d(X,Y,Z,U,V,W,spacing)
        X,Y,Z,U,V,W = _remove_nan_arrows(X,Y,Z,U,V,W)

        ax['vmin'] = kwargs.get('vmin', 0)
        ax['vmax'] = kwargs.get('vmax', np.max(np.sqrt(U**2 + V**2 + W**2), initial=0))

        # All the arrows are at y=z=0. Giving the y- and z-axis the same extent as the x-axis
        # makes the arrows point in the right direction, and their values there have no meaning.
        half_width = (x[-1] - x[0])/2
        for axis in ['y', 'z']:
            if not {axis+'lim', axis+'min', axis+'max'} & kwargs.keys():
                kwargs[axis+'lim'] = [-half_width, half_width]
                kwargs[axis+'ticks'] = kwargs.get(axis+'ticks', [])

        if not kwargs['field_is_nan']:
            # Scale factors
            vx_scale = kwargs.get('vx_scale', 1)
            vy_scale = kwargs.get('vy_scale', 1)
            vz_scale = kwargs.get('vz_scale', 1)

            _add_arrows(fig, ax, X, Y, Z, U, V, W, vx_scale, vy_scale, vz_scale, kwargs['colormap_object'], sizeref=2)
            _add_invisible_corners(fig, ax, [x[0], x[-1]], [-half_width, half_width], [-half_width, half_width])

    ###############################################################
    ########### DIMENSION: 2 - VECTOR-DIMENSION: 1 ################
    ###############################################################

    elif self.dim == 2 and vector_field.shape == (1,self.xRes,self.yRes):
  
        ax = tool_plotly_define_2d_plot_ax(fig, ax)

        X, Y = np.meshgrid(x, y, indexing='ij')

        U = vector_field[0]
        V = np.zeros(X.shape)

        X,Y,U,V = tool_add_spacing_2d(X,Y,U,V,spacing)
        X,Y,U,V = _remove_nan_arrows(X,Y,U,V)

        # Normalize the vectors
        max_vector = np.max(np.sqrt(U ** 2), initial=0)
        
        ax['vmin'] = kwargs.get('vmin', 0)
        ax['vmax'] = kwargs.get('vmax', np.max(max_vector))

        U = U / max(max_vector, 1e-12)

        # Scale factors
        vx_scale = kwargs.get('vx_scale', spacing*dx)

        # Scaling
        U = vx_scale*U

        
        fig = kwargs.get('fig', go.Figure())

        u = U.flatten()
        v = V.flatten()
        
        magnitude = np.sqrt(u**2 + v**2)
        magnitude_normalized = magnitude/max(np.max(magnitude, initial=0),1e-12)

        angle = np.arctan2(v, u)
        direction = np.array([np.cos(angle), np.sin(angle)]).T
        
        fig.add_trace(go.Scatter(
        x=X.flatten(),
        y=Y.flatten(),
        xaxis=ax['xN'],
        yaxis=ax['yN'],
        mode='markers',
        showlegend=False,
        marker=dict(symbol='arrow', 
            angle=90-angle.flatten()*180/np.pi, 
            size=2*spacing*magnitude_normalized.flatten(), 
            sizemode='diameter',
            color=magnitude.flatten(), 
            colorscale=kwargs['colormap_object'], 
            showscale=False,
            line=dict(color='black')
            ),
            hovertemplate='<b>x:</b> %{x:.1f}a0<br>' +
                        '<b>y:</b> %{y:.1f}a0<br>' +
                        '<b>ux:</b> %{customdata[0]:.2f}<br>' +
                        '<b>uy:</b> %{customdata[1]:.2f}<br>' +
                        '<b>|u|:</b> %{customdata[2]:.2f}<extra></extra>',
            customdata=np.stack((u.flatten(), v.flatten(),magnitude.flatten() ), axis=-1)  # Adding ux, uy and u as customdata
        )
        )

    ###############################################################
    ########### DIMENSION: 2 - VECTOR-DIMENSION: 2 ################
    ###############################################################

    elif self.dim == 2 and vector_field.shape == (2,self.xRes,self.yRes):

        ax = tool_plotly_define_2d_plot_ax(fig, ax)

        X, Y = np.meshgrid(x, y, indexing='ij')

        X, Y, U, V = tool_add_spacing_2d(X,Y,vector_field[0],vector_field[1],spacing)
        X, Y, U, V = _remove_nan_arrows(X, Y, U, V)

        u = U.flatten()
        v = V.flatten()
        
        magnitude = np.sqrt(u**2 + v**2)

        ax['vmin'] = kwargs.get('vmin', 0)
        ax['vmax'] = kwargs.get('vmax', np.max(magnitude, initial=0))

        magnitude_max = max(np.max(magnitude, initial=0),1e-12)
        magnitude_normalized = magnitude/magnitude_max

        angle = np.arctan2(v, u)
        direction = np.array([np.cos(angle), np.sin(angle)]).T
        
        if not kwargs['field_is_nan']:
            fig.add_trace(go.Scatter(
            x=X.flatten(),
            y=Y.flatten(),
            mode='markers',
            xaxis=ax['xN'],
            yaxis=ax['yN'],
            showlegend=False,
            marker=dict(symbol='arrow', 
                angle=90-angle.flatten()*180/np.pi, 
                size=4*spacing*magnitude_normalized.flatten(), 
                sizemode='diameter',
                color=magnitude.flatten(), 
                colorscale=kwargs['colormap_object'], 
                showscale=False,
                cmin=0,
                cmax=magnitude_max,
                line=dict(color='black')
                ),
                hovertemplate='<b>x:</b> %{x:.2f}a0<br>' +
                    '<b>y:</b> %{y:.2f}a0<br>' +
                    '<b>ux:</b> %{customdata[0]:.2e}<br>' +  
                    '<b>uy:</b> %{customdata[1]:.2e}<br>' +
                    '<b>|u|:</b> %{customdata[2]:.2e}<extra></extra>',
                customdata=np.stack((u.flatten(), v.flatten(), magnitude.flatten()), axis=-1)  # Adding ux, uy and u as customdata
            )
            )


    ###############################################################
    ########### DIMENSION: 2 - VECTOR-DIMENSION: 3 ################
    ###############################################################

    elif self.dim == 2 and vector_field.shape == (3,self.xRes,self.yRes):

        ax = tool_plotly_define_3d_plot_ax(fig, ax)
        
        X, Y, Z = np.meshgrid(x, y, np.array([0]), indexing='ij')
        U = np.zeros(X.shape)
        V = np.zeros(X.shape)
        W = np.zeros(X.shape)
        
        U[:,:,0] = vector_field[0]
        V[:,:,0] = vector_field[1]
        W[:,:,0] = vector_field[2]

        X,Y,Z,U,V,W = tool_add_spacing_3d(X,Y,Z,U,V,W,spacing)
        X,Y,Z,U,V,W = _remove_nan_arrows(X,Y,Z,U,V,W)

        ax['vmin'] = kwargs.get('vmin', 0)
        ax['vmax'] = kwargs.get('vmax', np.max(np.sqrt(U**2 + V**2 + W**2), initial=0))

        # All the arrows are at z=0, and the values on the z-axis have no meaning.
        widths = [x[-1] - x[0], y[-1] - y[0]]
        limits_are_given = any(axis+limit in kwargs for axis in 'xyz' for limit in ['lim', 'min', 'max'])
        if not {'zlim', 'zmin', 'zmax'} & kwargs.keys():
            kwargs['zlim'] = [-min(widths)/2, min(widths)/2]
            kwargs['zticks'] = kwargs.get('zticks', [])

        # The same length is as long along each axis, so that the arrows point in the right direction
        if not limits_are_given:
            # Arrows exactly at the limits would be partly cut away
            margin = 1e-3*max(widths)
            kwargs['xlim'] = self.a0*np.array([x[0] - margin, x[-1] + margin])
            kwargs['ylim'] = self.a0*np.array([y[0] - margin, y[-1] + margin])

            aspect = np.array([*widths, min(widths)])
            aspect = aspect/np.prod(aspect)**(1/3)
            fig.update_layout({ax['sceneN']: dict(aspectmode='manual',
                                                  aspectratio=dict(zip('xyz', aspect)))})

        if not kwargs['field_is_nan']:
            # Scale factors
            vx_scale = kwargs.get('vx_scale', 1)
            vy_scale = kwargs.get('vy_scale', 1)
            vz_scale = kwargs.get('vz_scale', 1)

            _add_arrows(fig, ax, X, Y, Z, U, V, W, vx_scale, vy_scale, vz_scale, kwargs['colormap_object'], sizeref=1)
            # The colors are only right if the data have the same extent along each axis
            corners = np.array([-1, 1])*max(widths)/2
            _add_invisible_corners(fig, ax, (x[0] + x[-1])/2 + corners, (y[0] + y[-1])/2 + corners, corners)

        kwargs['axis_equal'] = False

    ###############################################################
    ########### DIMENSION: 3 - VECTOR-DIMENSION: 1 ################
    ###############################################################

    elif self.dim == 3 and vector_field.shape == (1,self.xRes,self.yRes,self.zRes):

        ax = tool_plotly_define_3d_plot_ax(fig, ax)

        X, Y, Z = np.meshgrid(x, y, z, indexing='ij')              

        # Define the vector field
        U = vector_field[0]
        V = np.zeros(U.shape)
        W = np.zeros(U.shape)

        # Add spacing
        X,Y,Z,U,V,W = tool_add_spacing_3d(X,Y,Z,U,V,W,spacing)
        X,Y,Z,U,V,W = _remove_nan_arrows(X,Y,Z,U,V,W)

        # Normalize the vectors
        max_vector = np.max(np.sqrt(U ** 2), initial=0)

        ax['vmin'] = kwargs.get('vmin', 0)
        ax['vmax'] = kwargs.get('vmax', np.max(max_vector))

        U = U / max_vector

        # Scale factors
        vx_scale = kwargs.get('vx_scale', spacing*dx)

        # Scaling
        U = vx_scale*U

        if not kwargs['field_is_nan']:
            fig.add_trace(go.Cone(x=X.flatten(), 
                                    y=Y.flatten(), 
                                    z=Z.flatten(), 
                                    u=U.flatten(), 
                                    v=V.flatten(), 
                                    w=W.flatten(), 
                                    colorscale=kwargs['colormap_object'], 
                                    sizemode='scaled', 
                                    sizeref=1, 
                                    showscale=False,
                                    scene=ax['sceneN'],
                                    hovertemplate='<b>x:</b> %{x:.1f} a₀ <br>' +
                                                    '<b>y:</b> %{y:.1f} a₀ <br>' +
                                                    '<b>z:</b> %{z:.1f} a₀ <br>' +
                                                    '<b>ux:</b> %{u:.1f} <br>' +
                                                    '<b>uy:</b> %{v:.1f} <br>' +
                                                    '<b>uz:</b> %{w:.1f} <br>' +
                                                    '<b>|u|:</b> %{customdata:.1f}<extra></extra>',
                                                    customdata=np.sqrt(U**2 + V**2 + W**2).flatten()))

    ###############################################################
    ########### DIMENSION: 3 - VECTOR-DIMENSION: 2 ################
    ###############################################################

    elif self.dim == 3 and vector_field.shape == (2,self.xRes,self.yRes,self.zRes):

        ax = tool_plotly_define_3d_plot_ax(fig, ax)

        X, Y, Z = np.meshgrid(x, y, z, indexing='ij')

        # Define the vector field
        U = vector_field[0]
        V = vector_field[1]
        W = np.zeros(U.shape)

        # Add spacing
        X,Y,Z,U,V,W = tool_add_spacing_3d(X,Y,Z,U,V,W,spacing)
        X,Y,Z,U,V,W = _remove_nan_arrows(X,Y,Z,U,V,W)

        # Normalize the vectors
        max_vector = np.max(np.sqrt(U ** 2 + V ** 2), initial=0)

        ax['vmin'] = kwargs.get('vmin', 0)
        ax['vmax'] = kwargs.get('vmax', np.max(max_vector))

        U = U / max_vector
        V = V / max_vector

        # Scale factors
        vx_scale = kwargs.get('vx_scale', spacing*dx)
        vy_scale = kwargs.get('vy_scale', spacing*dy)

        # Scaling
        U = vx_scale*U
        V = vy_scale*V

        if not kwargs['field_is_nan']:
            fig.add_trace(go.Cone(x=X.flatten(), 
                                    y=Y.flatten(), 
                                    z=Z.flatten(), 
                                    u=U.flatten(), 
                                    v=V.flatten(), 
                                    w=W.flatten(), 
                                    colorscale=kwargs['colormap_object'], 
                                    sizemode='scaled', 
                                    sizeref=1, 
                                    showscale=False,
                                    scene=ax['sceneN'],
                                    hovertemplate='<b>x:</b> %{x:.1f} a₀ <br>' +
                                                    '<b>y:</b> %{y:.1f} a₀ <br>' +
                                                    '<b>z:</b> %{z:.1f} a₀ <br>' +
                                                    '<b>ux:</b> %{u:.1f} <br>' +
                                                    '<b>uy:</b> %{v:.1f} <br>' +
                                                    '<b>uz:</b> %{w:.1f} <br>' +
                                                    '<b>|u|:</b> %{customdata:.1f}<extra></extra>',
                                                    customdata=np.sqrt(U**2 + V**2 + W**2).flatten()))

    ###############################################################
    ########### DIMENSION: 3 - VECTOR-DIMENSION: 3 ################
    ###############################################################

    elif self.dim == 3 and vector_field.shape == (3,self.xRes,self.yRes,self.zRes):

        ax = tool_plotly_define_3d_plot_ax(fig, ax)

        X, Y, Z = np.meshgrid(x, y, z, indexing='ij')

        # Define the vector field
        U = vector_field[0]
        V = vector_field[1]
        W = vector_field[2]

        X,Y,Z,U,V,W = tool_add_spacing_3d(X,Y,Z,U,V,W,spacing)
        X,Y,Z,U,V,W = _remove_nan_arrows(X,Y,Z,U,V,W)

        max_vector = np.max(np.sqrt(U ** 2 + V ** 2 + W ** 2), initial=0)
        ax['vmin'] = kwargs.get('vmin', 0)
        ax['vmax'] = kwargs.get('vmax', np.max(max_vector))

        if not kwargs['field_is_nan']:
            fig.add_trace(go.Cone(x=X.flatten(), 
                                    y=Y.flatten(), 
                                    z=Z.flatten(), 
                                    u=U.flatten(), 
                                    v=V.flatten(), 
                                    w=W.flatten(), 
                                    colorscale=kwargs['colormap_object'], 
                                    sizemode='scaled', 
                                    sizeref=1, 
                                    showscale=False,
                                    scene=ax['sceneN'],
                                    hovertemplate='<b>x:</b> %{x:.1f} a₀ <br>' +
                                                    '<b>y:</b> %{y:.1f} a₀ <br>' +
                                                    '<b>z:</b> %{z:.1f} a₀ <br>' +
                                                    '<b>ux:</b> %{u:.1f} <br>' +
                                                    '<b>uy:</b> %{v:.1f} <br>' +
                                                    '<b>uz:</b> %{w:.1f} <br>' +
                                                    '<b>|u|:</b> %{customdata:.1f}<extra></extra>',
                                                    customdata=np.sqrt(U**2 + V**2 + W**2).flatten()))

    ###############################################################
    ###########     NON-VALID DIMENSION            ################
    ###############################################################

    else:
        raise Exception("You have entered an invalid field to the plot_vector_field function.")


    if kwargs['colorbar'] and not(ax['colorbar']) and not(kwargs['field_is_nan']):
        ax['colormap_object'] = kwargs['colormap_object']
        fig.add_trace(tool_plotly_colorbar(ax, type='normal'))
        ax['colorbar'] = True

    kwargs['fig'] = fig
    kwargs['ax'] = ax
    tool_set_plot_axis_properties_plotly(self, **kwargs)
    return fig, ax