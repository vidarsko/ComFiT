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

class TestPlotVectorField(unittest.TestCase):

    def tearDown(self):
        import matplotlib.pyplot as plt
        plt.close('all')

    def test_nan_values(self):
        """Arrows with nan values are left out, and the rest are drawn."""
        for plot_lib in ['plotly', 'matplotlib']:
            for dim in [1, 2, 3]:
                bs = cf.BaseSystem(dim, xRes=9, **{k: 9 for k in ['yRes', 'zRes'][:dim-1]}, plot_lib=plot_lib)
                component = np.sin(bs.x) + 2 + np.zeros(bs.dims)
                component_nan = component.copy()
                component_nan[(slice(2, 5),)*dim] = np.nan

                for n in [1, 2, 3]:
                    for name, field in [('some nan', component_nan), ('zero', 0*component), ('all nan', np.nan*component)]:
                        with self.subTest(plot_lib=plot_lib, dim=dim, n=n, field=name):
                            fig, ax = bs.plot_vector_field(np.array([field]*n), spacing=1)

                            if plot_lib == 'matplotlib':
                                fig.canvas.draw()
                            elif name == 'some nan' and (dim, n) != (1, 1):
                                # (1, 1) is drawn as a line
                                arrows = fig.data[0]
                                self.assertEqual(len(arrows.x), 9**dim - 3**dim)
                                lengths = arrows.marker.size if dim == 2 and n < 3 else arrows.u + arrows.v + arrows.w
                                self.assertTrue(np.all(np.isfinite(lengths)))

    def test_all_matplotlib(self):
        plot_lib = 'matplotlib'

        bs = cf.BaseSystem(1, plot_lib=plot_lib)
        fig, axs = bs.plot_subplots(3,3)

        for dim in [1,2,3]:
            bs = cf.BaseSystem(dim, plot_lib=plot_lib)

            for n in [1,2,3]:

                if dim == 1 and n == 1:
                    vector_field = [bs.x]
                elif dim == 1 and n == 2:
                    vector_field = [bs.x, 2*bs.x]
                elif dim == 1 and n == 3:
                    vector_field = [bs.x, 2*bs.x, 3*bs.x]
                elif dim == 2 and n == 1:
                    vector_field = [bs.x]
                elif dim == 2 and n == 2:
                    vector_field = [bs.x, bs.y]
                elif dim == 2 and n == 3:
                    vector_field = [bs.x, bs.y, 2*bs.x]
                elif dim == 3 and n == 1:
                    vector_field = [bs.x+bs.y]
                elif dim == 3 and n == 2:
                    vector_field = [bs.x+bs.y, 2*bs.x+2*bs.y]
                elif dim == 3 and n == 3:
                    vector_field = [bs.x+bs.y, 2*bs.x+2*bs.y, 3*bs.x+3*bs.y]

                try:
                    bs.plot_vector_field(vector_field, fig=fig, ax=axs[dim-1][n-1])
                except Exception as e:
                    self.fail(f'plot_vector_field failed for dim={dim}, n={n} with error: {e}')

        if show_plots:
            bs.show(fig)

    def test_all_plotly(self):
        plot_lib = 'plotly'

        bs = cf.BaseSystem(1, plot_lib=plot_lib)
        fig, axs = bs.plot_subplots(3,3)

        for dim in [1,2,3]:
            bs = cf.BaseSystem(dim, plot_lib=plot_lib)

            for n in [1,2,3]:

                if dim == 1 and n == 1:
                    vector_field = [bs.x]
                elif dim == 1 and n == 2:
                    vector_field = [bs.x, 2*bs.x]
                elif dim == 1 and n == 3:
                    vector_field = [bs.x, 2*bs.x, 3*bs.x]
                elif dim == 2 and n == 1:
                    vector_field = [bs.x]
                elif dim == 2 and n == 2:
                    vector_field = [bs.x, bs.y]
                elif dim == 2 and n == 3:
                    vector_field = [bs.x, bs.y, 2*bs.x]
                elif dim == 3 and n == 1:
                    vector_field = [bs.x+bs.y]
                elif dim == 3 and n == 2:
                    vector_field = [bs.x+bs.y, 2*bs.x+2*bs.y]
                elif dim == 3 and n == 3:
                    vector_field = [bs.x+bs.y, 2*bs.x+2*bs.y, 3*bs.x+3*bs.y]

                try:
                    bs.plot_vector_field(vector_field, fig=fig, ax=axs[dim-1][n-1])
                except Exception as e:
                    self.fail(f'plot_vector_field failed for dim={dim}, n={n} with error: {e}')

        if show_plots:
            bs.show(fig)

    def test_all_plotly_with_colorbar(self):
        plot_lib = 'plotly'

        bs = cf.BaseSystem(1, plot_lib=plot_lib)
        fig, axs = bs.plot_subplots(3,3)

        for dim in [1,2,3]:
            bs = cf.BaseSystem(dim, plot_lib=plot_lib)

            for n in [1,2,3]:

                if dim == 1 and n == 1:
                    vector_field = [bs.x]
                elif dim == 1 and n == 2:
                    vector_field = [bs.x, 2*bs.x]
                elif dim == 1 and n == 3:
                    vector_field = [bs.x, 2*bs.x, 3*bs.x]
                elif dim == 2 and n == 1:
                    vector_field = [bs.x]
                elif dim == 2 and n == 2:
                    vector_field = [bs.x, bs.y]
                elif dim == 2 and n == 3:
                    vector_field = [bs.x, bs.y, 2*bs.x]
                elif dim == 3 and n == 1:
                    vector_field = [bs.x+bs.y]
                elif dim == 3 and n == 2:
                    vector_field = [bs.x+bs.y, 2*bs.x+2*bs.y]
                elif dim == 3 and n == 3:
                    vector_field = [bs.x+bs.y, 2*bs.x+2*bs.y, 3*bs.x+3*bs.y]

                try:
                    bs.plot_vector_field(vector_field, fig=fig, ax=axs[dim-1][n-1], colorbar=True, colormap='sunburst')
                except Exception as e:
                    self.fail(f'plot_vector_field failed for dim={dim}, n={n} with error: {e}')

        if show_plots:
            bs.show(fig)

if __name__ == '__main__':
    unittest.main()