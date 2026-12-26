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

class TestPlotComplexField(unittest.TestCase):

    def tearDown(self):
        import matplotlib.pyplot as plt
        plt.close('all')

    def test_nan_values(self):
        """Complex fields with nan values, or that are zero everywhere, can be plotted."""
        for plot_lib in ['plotly', 'matplotlib']:
            for dim in [1, 2, 3]:
                bs = cf.BaseSystem(dim, xRes=13, **{k: 13 for k in ['yRes', 'zRes'][:dim-1]}, plot_lib=plot_lib)
                field = (np.sin(bs.x/2) + np.zeros(bs.dims))*np.exp(1j*bs.x)
                field_nan = field.copy()
                field_nan[(slice(4, 9),)*dim] = np.nan

                for plot_method in {1: [None], 2: ['phase_angle', '3Dsurface'], 3: ['phase_blob', 'phase_angle']}[dim]:
                    kwargs = {} if plot_method is None else {'plot_method': plot_method}
                    for name, psi in [('some nan', field_nan), ('zero', 0*field), ('all nan', np.nan*field)]:
                        with self.subTest(plot_lib=plot_lib, dim=dim, plot_method=plot_method, field=name):
                            fig, ax = bs.plot_complex_field(psi, **kwargs)
                            if plot_lib == 'matplotlib':
                                fig.canvas.draw()

    def test_nan_values_do_not_hide_the_rest_of_the_field(self):
        """One nan value does not make the whole field blank."""
        bs = cf.BaseSystem(2, xRes=9, yRes=9, plot_lib='matplotlib')
        field = np.ones(bs.dims)*np.exp(1j*bs.x)
        field[4, 4] = np.nan

        fig, ax = bs.plot_complex_field(field, colorbar=False)
        alpha = np.array(ax.collections[0].get_alpha()).reshape(bs.dims)
        self.assertEqual(alpha[4, 4], 0)
        self.assertEqual(np.sum(alpha), 80)

        fig, ax = bs.plot_complex_field(field, plot_lib='plotly', grid=False)
        image = np.array(fig.data[0].z)
        self.assertTrue(np.all(image[4, 4, :3] == 255))
        self.assertFalse(np.any(np.all(np.delete(image[..., :3].reshape(-1, 3), 40, axis=0) == 255, axis=1)))

        bs = cf.BaseSystem(3, xRes=13, yRes=13, zRes=13, plot_lib='plotly')
        field = np.sin(bs.x/2)*np.exp(1j*bs.y) + 0*bs.z
        field[4:7, 4:7, 4:7] = np.nan
        fig, ax = bs.plot_complex_field(field, colorbar=False)
        self.assertGreater(len(fig.data[0].i), 0)

    def test_1D(self):
        for plot_lib in ['plotly', 'matplotlib']:
            # Initialize BaseSystem object
            bs = cf.BaseSystem(1, plot_lib=plot_lib, xlim=[-10,10])
            # Create field
            field = (bs.x+1j*bs.x)/200
            fig, ax = bs.plot_complex_field(field, colorbar=True)
            if show_plots:
                bs.show(fig)
            self.assertIsNotNone(fig, msg=f'plot_complex_field in 1D failed for plot_lib={plot_lib}')

    def test_2D(self):
        for plot_lib in ['plotly', 'matplotlib']:
            # Initialize BaseSystem object
            bs = cf.BaseSystem(2, plot_lib=plot_lib, xlim=[-10,10], ylim=[-10,10])
            # Create field
            field = (bs.x+1j*bs.y)/200
            fig, ax = bs.plot_complex_field(field, colorbar=True)
            if show_plots:
                bs.show(fig)
            self.assertIsNotNone(fig, msg=f'plot_complex_field in 2D failed for plot_lib={plot_lib}')

    def test_3D(self):
        for plot_lib in ['plotly', 'matplotlib']:
            # Initialize BaseSystem object
            bs = cf.BaseSystem(3, plot_lib=plot_lib, xlim=[-10,10], ylim=[-10,10], zlim=[-10,10])
            # Create field
            field = (bs.x+1j*bs.y+1j*bs.z)/200
            fig, ax = bs.plot_complex_field(field, colorbar=True)
            if show_plots:
                bs.show(fig)
            self.assertIsNotNone(fig, msg=f'plot_complex_field in 3D failed for plot_lib={plot_lib}')

    def test_colorbar_1D(self):
        for plot_lib in ['plotly', 'matplotlib']:
            # Initialize BaseSystem object
            bs = cf.BaseSystem(1, plot_lib=plot_lib, xlim=[-10,10])
            colormap = 'angle'
            # Create field
            field = (bs.x+1j*bs.x)/200
            fig, ax = bs.plot_complex_field(field, colorbar=True, colormap=colormap)
            if show_plots:
                bs.show(fig)
            self.assertIsNotNone(fig, msg=f'plot_complex_field in 1D with custom colorbar failed for plot_lib={plot_lib}')

    def test_colorbar_2D(self):
        for plot_lib in ['plotly', 'matplotlib']:
            # Initialize BaseSystem object
            bs = cf.BaseSystem(2, plot_lib=plot_lib, xlim=[-10,10], ylim=[-10,10])
            colormap = 'angle'
            # Create field
            field = (bs.x+1j*bs.y)/200
            fig, ax = bs.plot_complex_field(field, colorbar=True, colormap=colormap)
            if show_plots:
                bs.show(fig)
            self.assertIsNotNone(fig, msg=f'plot_complex_field in 2D with custom colorbar failed for plot_lib={plot_lib}')

    def test_colorbar_3D(self):
        for plot_lib in ['plotly', 'matplotlib']:
            # Initialize BaseSystem object
            bs = cf.BaseSystem(3, plot_lib=plot_lib, xlim=[-10,10], ylim=[-10,10], zlim=[-10,10])
            colormap = 'angle'
            # Create field
            field = (bs.x+1j*bs.y+1j*bs.z)/200
            fig, ax = bs.plot_complex_field(field, colorbar=True, colormap=colormap)
            if show_plots:
                bs.show(fig)
            self.assertIsNotNone(fig, msg=f'plot_complex_field in 3D with custom colorbar failed for plot_lib={plot_lib}')

if __name__ == '__main__':
    unittest.main()