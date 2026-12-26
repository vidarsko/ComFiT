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

if __name__ == '__main__':
  unittest.main()