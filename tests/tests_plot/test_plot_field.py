import unittest
import sys
import os

# Run 
# Adjust the path to import the comfit package
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '../../')))
import comfit as cf
import numpy as np
import scipy as sp

show_plots = False

class TestPlotField(unittest.TestCase):

  def tearDown(self):
      import matplotlib.pyplot as plt
      plt.close('all')

  def test_1D(self):
    for plot_lib in ['plotly', 'matplotlib']:
      # Initialize BaseSystem object
      bs = cf.BaseSystem(1, plot_lib=plot_lib, xlim=[-10,10])
      # Create field
      field = bs.x/200
      fig, ax = bs.plot_field(field)
      if show_plots:
        bs.show(fig)
      self.assertIsNotNone(fig, msg=f'plot_field in 1D failed for plot_lib={plot_lib}')

  def test_2D(self):
    for plot_lib in ['plotly', 'matplotlib']:
      # Initialize BaseSystem object
      bs = cf.BaseSystem(2, plot_lib=plot_lib, xlim=[-10,10], ylim=[-10,10])
      # Create field
      field = (bs.x+bs.y)/200
      fig, ax = bs.plot_field(field)
      if show_plots:
        bs.show(fig)
      self.assertIsNotNone(fig, msg=f'plot_field in 2D failed for plot_lib={plot_lib}')

  def test_3D(self):
    for plot_lib in ['plotly', 'matplotlib']:
      # Initialize BaseSystem object
      bs = cf.BaseSystem(3, plot_lib=plot_lib, xlim=[-10,10], ylim=[-10,10], zlim=[-10,10])
      # Create field
      field = (bs.x+bs.y+bs.z)/200
      fig, ax = bs.plot_field(field)
      if show_plots:
        bs.show(fig)
      self.assertIsNotNone(fig, msg=f'plot_field in 3D failed for plot_lib={plot_lib}')

  def test_colorbar_1D(self):
    for plot_lib in ['plotly', 'matplotlib']:
      # Initialize BaseSystem object
      bs = cf.BaseSystem(1, plot_lib=plot_lib, xlim=[-10,10])
      colormap = 'sunburst'
      # Create field
      field = bs.x/200
      fig, ax = bs.plot_field(field, colorbar=True, colormap=colormap)
      if show_plots:
        bs.show(fig)
      self.assertIsNotNone(fig, msg=f'plot_field in 1D with custom colorbar failed for plot_lib={plot_lib}')

  def test_colorbar_2D(self):
    for plot_lib in ['plotly', 'matplotlib']:
      # Initialize BaseSystem object
      bs = cf.BaseSystem(2, plot_lib=plot_lib, xlim=[-10,10], ylim=[-10,10])
      colormap = 'sunburst'
      # Create field
      field = (bs.x+bs.y)/200
      fig, ax = bs.plot_field(field, colorbar=True, colormap=colormap)
      if show_plots:
        bs.show(fig)
      self.assertIsNotNone(fig, msg=f'plot_field in 2D with custom colorbar failed for plot_lib={plot_lib}')

  def test_colorbar_3D(self):
    for plot_lib in ['plotly', 'matplotlib']:
      # Initialize BaseSystem object
      bs = cf.BaseSystem(3, plot_lib=plot_lib, xlim=[-10,10], ylim=[-10,10], zlim=[-10,10])
      colormap = 'sunburst'
      # Create field
      field = (bs.x+bs.y+bs.z)/200
      fig, ax = bs.plot_field(field, colorbar=True, colormap=colormap)
      if show_plots:
        bs.show(fig)
      self.assertIsNotNone(fig, msg=f'plot_field in 3D with custom colorbar failed for plot_lib={plot_lib}')

  def test_opacity(self):
    for dim, default in [(2, 1), (3, 0.5)]:
      for plot_lib in ['plotly', 'matplotlib']:
        with self.subTest(dim=dim, plot_lib=plot_lib):
          bs = cf.BaseSystem(dim, plot_lib=plot_lib, xRes=11, yRes=11, zRes=11 if dim == 3 else 1)
          field = bs.x + bs.y + (bs.z if dim == 3 else 0)
          for kwargs, expected in [({}, default), ({'opacity': 0.2}, 0.2)]:
            fig, ax = bs.plot_field(field, **kwargs)
            opacity = fig.data[0].opacity if plot_lib == 'plotly' else ax.collections[0].get_alpha()
            self.assertEqual(opacity, expected)

  def test_alpha_is_replaced_by_opacity(self):
    for plot_lib in ['plotly', 'matplotlib']:
      bs = cf.BaseSystem(3, plot_lib=plot_lib, xRes=7, yRes=7, zRes=7)
      field = bs.x + bs.y + bs.z + 1.0
      psi = field*np.exp(1j*field/5)
      vector_field = np.array([field, field, field])
      plots = {
        'plot_field': lambda **kwargs: bs.plot_field(field, **kwargs),
        'plot_field_in_plane': lambda **kwargs: bs.plot_field_in_plane(field, **kwargs),
        'plot_complex_field': lambda **kwargs: bs.plot_complex_field(psi, **kwargs),
        'plot_complex_field, blob': lambda **kwargs: bs.plot_complex_field(psi, plot_method='phase_blob', **kwargs),
        'plot_complex_field_in_plane': lambda **kwargs: bs.plot_complex_field_in_plane(psi, **kwargs),
        'plot_angle_field': lambda **kwargs: bs.plot_angle_field(np.angle(psi), **kwargs),
        'plot_vector_field': lambda **kwargs: bs.plot_vector_field(vector_field, **kwargs),
        'plot_vector_field_in_plane': lambda **kwargs: bs.plot_vector_field_in_plane(vector_field, **kwargs),
      }
      for name, plot in plots.items():
        with self.subTest(plot_lib=plot_lib, plot=name):
          with self.assertRaisesRegex(TypeError, 'opacity'):
            plot(alpha=0.2)
          # opacity is allowed in all the functions
          plot(opacity=0.2)
      with self.assertRaisesRegex(TypeError, 'opacity'):
        bs.plot_nodes([], alpha=0.2)

  def test_plot_nodes_position(self):
    # The axes are in units of a0, so the positions of the nodes must be as well
    position = np.array([3.0, 6.0, 9.0])
    for dim in [2, 3]:
      for plot_lib in ['plotly', 'matplotlib']:
        with self.subTest(dim=dim, plot_lib=plot_lib):
          bs = cf.BaseSystem(dim, plot_lib=plot_lib, xRes=21, yRes=21, zRes=21 if dim == 3 else 1)
          bs.a0 = 3.0
          node = {'position': position[:dim]}
          if dim == 3:
            node['tangent_vector'] = np.array([0, 0, 1])
          fig, ax = bs.plot_nodes([node])

          if plot_lib == 'plotly':
            plotted = [getattr(fig.data[0], axis)[0] for axis in 'xyz'[:dim]]
          elif dim == 3:
            plotted = [coordinates[0] for coordinates in ax.collections[-1]._offsets3d]
          else:
            plotted = ax.collections[-1].get_offsets()[0]
          np.testing.assert_allclose(plotted, position[:dim]/bs.a0)

  def test_plot_nodes_arrows_3D(self):
    # All the vectors of the nodes are shown in plotly, with the right start, direction and relative length
    bs = cf.BaseSystem(3, plot_lib='plotly', xRes=21, yRes=21, zRes=21)
    bs.a0 = 2.0
    nodes = [{'position': np.array([4.0, 8.0, 10.0]), 'tangent_vector': np.array([0, 0, 1]),
              'Burgers_vector': np.array([1.0, -1.0, 1.0]), 'velocity': np.array([3.0, 0, 4.0]),
              'rotation_vector': np.array([0, 1.0, 0])},
             {'position': np.array([12.0, 8.0, 10.0]), 'tangent_vector': np.array([0, 1, 0]),
              'Burgers_vector': np.array([1.0, 1.0, 1.0]), 'velocity': np.array([0, 2.5, 0]),
              'rotation_vector': np.array([1.0, 0, 0])}]
    fig, ax = bs.plot_nodes(nodes)
    traces = {trace.name: trace for trace in fig.data}

    for vector in ['tangent_vector', 'Burgers_vector', 'velocity', 'rotation_vector']:
      with self.subTest(vector=vector):
        trace = traces[vector.replace('_', ' ')]
        points = np.stack([trace.x, trace.y, trace.z], axis=-1).reshape(len(nodes), -1, 3)
        longest = max(np.linalg.norm(node[vector]) for node in nodes)
        for node, (start, tip) in zip(nodes, points[:, :2]):
          np.testing.assert_allclose(start, node['position']/bs.a0)
          np.testing.assert_allclose(tip - start, 0.1*21/bs.a0*node[vector]/longest, atol=1e-12)

    # Nodes at rest have no direction to show
    for node in nodes:
      node['velocity'] = np.zeros(3)
    fig, ax = bs.plot_nodes(nodes)
    self.assertNotIn('velocity', [trace.name for trace in fig.data])

  def test_constant_field_with_rounding_errors_3D(self):
    """There is no surface to draw, but the plot must not crash"""
    for plot_lib in ['matplotlib', 'plotly']:
      bs = cf.BaseSystem(3, xRes=9, yRes=9, zRes=9, plot_lib=plot_lib)
      noise = 1e-15*np.random.default_rng(0).normal(size=bs.dims)

      with self.subTest(plot_lib=plot_lib, function='plot_field'):
        bs.plot_field(1 + noise)
        bs.plot_field(1 + noise, number_of_layers=3)

      for angle in [np.pi/3, 2*np.pi/3, np.pi]:
        with self.subTest(plot_lib=plot_lib, function='plot_complex_field', angle=angle):
          bs.plot_complex_field(np.exp(1j*(angle + noise)), plot_method='phase_angle')


if __name__ == '__main__':
  unittest.main()