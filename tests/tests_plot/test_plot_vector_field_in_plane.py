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

    def test_arrows_are_in_the_plane(self):
        """The arrows lie in the given plane, and show the field at their position."""
        bs = cf.BaseSystem(3, xlim=[0, 10], ylim=[20, 34], zlim=[50, 70], xRes=11, yRes=15, zRes=21, plot_lib='plotly')
        position = np.array([5.2, 27.3, 60.4])
        field = np.array([bs.x + 0*bs.y + 0*bs.z, 0*bs.x + bs.y + 0*bs.z, 0*bs.x + 0*bs.y + bs.z])

        for normal_vector in [[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 2, 3]]:
            with self.subTest(normal_vector=normal_vector):
                fig, ax = bs.plot_vector_field_in_plane(field, position=position, normal_vector=normal_vector, spacing=1,
                                                        vx_scale=1, vy_scale=1, vz_scale=1)
                arrows = fig.data[0]
                points = np.array([arrows.x, arrows.y, arrows.z])
                self.assertGreater(points.shape[1], 50)
                np.testing.assert_allclose(np.dot(normal_vector, points - position[:, None]), 0, atol=1e-3)

                # The field is the position itself, normalized by its largest length and
                # taken from the nearest grid point
                shown = np.array([arrows.u, arrows.v, arrows.w])
                shown = shown*ax['vmax']
                self.assertLess(np.max(np.abs(shown - points)), 1)

                fig, ax = bs.plot_vector_field_in_plane(field, position=position, normal_vector=normal_vector, spacing=1,
                                                        plot_lib='matplotlib')
                # The first segments are the shafts, which end at the position of the arrow
                shafts = ax.collections[0]._segments3d[:points.shape[1]]
                np.testing.assert_allclose(np.array([shaft[1] for shaft in shafts]).T, points, atol=1e-3)

    def test_arrows_are_not_too_close(self):
        """Arrows at the same position would make plotly shrink all of them to nothing."""
        bs = cf.BaseSystem(3, xRes=11, yRes=11, zRes=11, plot_lib='plotly')
        field = np.ones([3] + bs.dims)

        for normal_vector, position in [([1, 1, 1], None), ([0, 1, 1], [2, 3, 3]), ([1, 2, 3], [5.2, 5.3, 5.4]), ([0, 0, 1], [5, 5, 5])]:
            with self.subTest(normal_vector=normal_vector):
                fig, ax = bs.plot_vector_field_in_plane(field, normal_vector=normal_vector, position=position, spacing=1)
                arrows = fig.data[0]
                points = np.array([arrows.x, arrows.y, arrows.z]).T
                self.assertGreater(len(points), 50)
                self.assertGreater(np.min(sp.spatial.distance.pdist(points)), 0.49)

                # The data span the whole system, so that plotly scales the axes equally
                np.testing.assert_allclose([fig.data[1].x, fig.data[1].y, fig.data[1].z], [[0, 10]]*3)

    def test_all_matplotlib(self):
        plot_lib = 'matplotlib'

        bs = cf.BaseSystem(1, plot_lib=plot_lib)
        fig, axs = bs.plot_subplots(1,3)

        bs = cf.BaseSystem(3, plot_lib=plot_lib)

        for n in [1,2,3]:

            if n == 1:
                vector_field = [bs.x+bs.y]
            elif n == 2:
                vector_field = [bs.x+bs.y, 2*bs.x+2*bs.y]
            elif n == 3:
                vector_field = [bs.x+bs.y, 2*bs.x+2*bs.y, 3*bs.x+3*bs.y]

            try:
                bs.plot_vector_field_in_plane(vector_field, fig=fig, ax=axs[n-1],spacing=1000)
            except Exception as e:
                self.fail(f'plot_vector_field failed for n={n} with error: {e}')

        if show_plots:
            bs.show(fig)

    def test_all_plotly(self):
        plot_lib = 'plotly'

        bs = cf.BaseSystem(1, plot_lib=plot_lib)
        fig, axs = bs.plot_subplots(1,3)

        bs = cf.BaseSystem(3, plot_lib=plot_lib)

        for n in [1,2,3]:

            if n == 1:
                vector_field = [bs.x+bs.y]
            elif n == 2:
                vector_field = [bs.x+bs.y, 2*bs.x+2*bs.y]
            elif n == 3:
                vector_field = [bs.x+bs.y, 2*bs.x+2*bs.y, 3*bs.x+3*bs.y]

            try:
                bs.plot_vector_field_in_plane(vector_field, fig=fig, ax=axs[n-1])
            except Exception as e:
                self.fail(f'plot_vector_field_in_plane with plotly failed for n={n} with error: {e}')

        if show_plots:
            bs.show(fig)
        # bs.show(fig)

    # def test_all_plotly_with_colorbar(self):
    #     plot_lib = 'plotly'

    #     bs = cf.BaseSystem(1, plot_lib=plot_lib)
    #     fig, axs = bs.plot_subplots(1,3)


    #     bs = cf.BaseSystem(3, plot_lib=plot_lib)

    #     for n in [1,2,3]:

    #         if n == 1:
    #             vector_field = [bs.x+bs.y]
    #         elif n == 2:
    #             vector_field = [bs.x+bs.y, 2*bs.x+2*bs.y]
    #         elif n == 3:
    #             vector_field = [bs.x+bs.y, 2*bs.x+2*bs.y, 3*bs.x+3*bs.y]

    #         try:
    #             bs.plot_vector_field_in_plane(vector_field, fig=fig, ax=axs[n-1], colorbar=True, colormap='sunburst')
    #         except Exception as e:
    #             self.fail(f'plot_vector_field_in_plane with plotly and custom colorbar failed for n={n} with error: {e}')

        # bs.show(fig)

if __name__ == '__main__':
    unittest.main()