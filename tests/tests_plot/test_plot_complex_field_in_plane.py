import unittest
import sys
import os

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '../../')))
import comfit as cf
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '../../')))
import comfit as cf
import numpy as np
import scipy as sp


show_plots = False

class TestPlotComplexFieldInPlane(unittest.TestCase):

    def tearDown(self):
        import matplotlib.pyplot as plt
        plt.close('all')

    def test(self):
        for plot_lib in ['matplotlib', 'plotly']:
            # Initialize BaseSystem object
            bs = cf.BaseSystem(3, plot_lib=plot_lib, xlim=[-10,10], ylim=[-10,10], zlim=[-10,10])
            # Create complex_field
            complex_field = (bs.x+bs.y+bs.z) + 1j*(bs.x-bs.y+bs.z)
            fig, ax = bs.plot_complex_field_in_plane(complex_field)
            if show_plots:
                bs.show(fig)
            self.assertIsNotNone(fig, msg=f'plot_complex_field_in_plane in 3D failed for plot_lib={plot_lib}')

    def test_phase_colors_matplotlib(self):
        """The phase is shown with the cyclic angle colormap, unless another one is given."""
        bs = cf.BaseSystem(3, plot_lib='matplotlib', xRes=7, yRes=7, zRes=7)
        phase = np.full(bs.dims, 1.0)
        plots = {
            'complex field': lambda **kwargs: bs.plot_complex_field_in_plane(np.exp(1j*phase), **kwargs),
            'angle field': lambda **kwargs: bs.plot_angle_field_in_plane(phase, **kwargs),
        }
        for name, plot in plots.items():
            for kwargs, colormap in [({}, 'angle'), ({'colormap': 'winter'}, 'winter')]:
                with self.subTest(plot=name, colormap=colormap):
                    fig, ax = plot(**kwargs)
                    cmap = cf.tool_colormap(colormap, plot_lib='matplotlib')
                    expected = cmap((1 + np.pi)/(2*np.pi))
                    colors = ax.collections[0].get_facecolor()
                    np.testing.assert_allclose(colors, np.tile(expected, (len(colors), 1)), atol=1e-6)

                    # The colorbar has the same colormap
                    colorbar = fig.axes[1]._colorbar
                    np.testing.assert_allclose(colorbar.cmap(np.linspace(0, 1, 9)), cmap(np.linspace(0, 1, 9)))

    def test_colorbar(self):
        for plot_lib in ['matplotlib', 'plotly']:
            # Initialize BaseSystem object
            bs = cf.BaseSystem(3, plot_lib=plot_lib, xlim=[-10,10], ylim=[-10,10], zlim=[-10,10])
            colormap = 'winter'
            # Create complex_field
            complex_field = (bs.x+bs.y+bs.z) + 1j*(bs.x-bs.y+bs.z)
            fig, ax = bs.plot_complex_field_in_plane(complex_field, colorbar=True, colormap=colormap)
            if show_plots:
                bs.show(fig)
            self.assertIsNotNone(fig, msg=f'plot_complex_field_in_plane in 3D with custom colorbar failed for plot_lib={plot_lib}')

if __name__ == '__main__':
  unittest.main()