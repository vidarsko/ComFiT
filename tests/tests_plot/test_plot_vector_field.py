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

    def test_1d_system_plotly_arrows(self):
        """In 1D, the axes have the same extent, so that the arrows have the right
        direction and color, also in subplots (issue #50)."""
        bs = cf.BaseSystem(1, xRes=101, plot_lib='plotly')
        components = [np.sin(bs.x/10), np.cos(bs.x/10), 0.5*np.cos(bs.x/5)]

        fig, axs = bs.plot_subplots(2, 2)
        for amplitude, axs_row in zip([1, 20], axs):
            for n, ax in zip([2, 3], axs_row):
                with self.subTest(amplitude=amplitude, n=n):
                    field = amplitude*np.array(components[:n])
                    number_of_traces = len(fig.data)
                    fig, ax = bs.plot_vector_field(field, fig=fig, ax=ax, spacing=5)
                    arrows, extent = fig.data[number_of_traces:number_of_traces + 2]

                    # The components are drawn unscaled
                    drawn = np.array([arrows.u, arrows.v, arrows.w][3-n:])
                    np.testing.assert_allclose(drawn, field[:, ::5])
                    np.testing.assert_allclose(arrows.customdata[:, 3], np.linalg.norm(drawn, axis=0))
                    self.assertEqual(arrows.cmin, 0)
                    self.assertAlmostEqual(arrows.cmax, np.max(np.linalg.norm(drawn, axis=0)))

                    # The data and the axes have the same extent in all directions
                    scene = fig.layout[ax['sceneN']]
                    self.assertEqual(extent.scene, arrows.scene)
                    for coordinate, axis in zip([extent.x, extent.y, extent.z], [scene.xaxis, scene.yaxis, scene.zaxis]):
                        self.assertAlmostEqual(np.ptp(coordinate), 100)
                        self.assertAlmostEqual(np.ptp(axis.range), 100)

    def test_2d_system_three_components_plotly_arrows(self):
        """The arrows have the right direction and color, also in systems that are not square."""
        for xRes, yRes in [(31, 31), (61, 21)]:
            with self.subTest(xRes=xRes, yRes=yRes):
                bs = cf.BaseSystem(2, xRes=xRes, yRes=yRes, plot_lib='plotly')
                bs.a0 = 2
                field = 3*np.array([np.cos(bs.x/8)*np.ones(bs.dims), np.sin(bs.x/8)*np.cos(bs.y/8), np.sin(bs.x/8)*np.sin(bs.y/8)])
                fig, ax = bs.plot_vector_field(field, spacing=5)
                arrows, extent = fig.data[:2]

                # The components are drawn unscaled
                np.testing.assert_allclose(np.array([arrows.u, arrows.v, arrows.w]), field[:, ::5, ::5].reshape(3, -1))
                np.testing.assert_allclose(arrows.customdata[:, 3], 3)
                self.assertEqual(arrows.cmin, 0)
                self.assertAlmostEqual(arrows.cmax, 3)

                # The data have the same extent in all directions
                self.assertEqual(extent.scene, arrows.scene)
                for coordinate in [extent.x, extent.y, extent.z]:
                    self.assertAlmostEqual(np.ptp(coordinate), (max(xRes, yRes) - 1)/2)

                # The same length is as long along each axis, and no arrow is at the limits
                scene = fig.layout[ax['sceneN']]
                self.assertEqual(scene.aspectmode, 'manual')
                ratios = [np.ptp(axis.range)/scene.aspectratio[name] for name, axis in
                          [('x', scene.xaxis), ('y', scene.yaxis), ('z', scene.zaxis)]]
                np.testing.assert_allclose(ratios, ratios[0], rtol=0.02)
                for positions, axis in [(arrows.x, scene.xaxis), (arrows.y, scene.yaxis)]:
                    self.assertLess(axis.range[0], np.min(positions))
                    self.assertGreater(axis.range[1], np.max(positions))

    def test_3d_system_plotly_arrows(self):
        """The arrows have the right color, also in systems that are not cubic."""
        for xRes in [11, 31]:
            bs = cf.BaseSystem(3, xRes=xRes, yRes=11, zRes=11, plot_lib='plotly')
            o = np.zeros(bs.dims)
            components = 3*np.array([np.cos(bs.x/8) + o, np.sin(bs.x/8)*np.cos(bs.y/8) + o, np.sin(bs.x/8)*np.sin(bs.y/8) + o])
            plots = {
                'one component': lambda **kwargs: bs.plot_vector_field(components[:1], spacing=5, **kwargs),
                'two components': lambda **kwargs: bs.plot_vector_field(components[:2], spacing=5, **kwargs),
                'three components': lambda **kwargs: bs.plot_vector_field(components, spacing=5, **kwargs),
                'in plane': lambda **kwargs: bs.plot_vector_field_in_plane(components, **kwargs),
            }
            for name, plot in plots.items():
                for scale in [1, 5]:
                    with self.subTest(xRes=xRes, plot=name, scale=scale):
                        fig, ax = plot(vx_scale=scale, vy_scale=scale, vz_scale=scale)
                        arrows, extent = fig.data[:2]

                        # The colors follow the actual lengths
                        lengths = np.linalg.norm([arrows.u, arrows.v, arrows.w], axis=0)
                        np.testing.assert_allclose(arrows.customdata[:, 3], lengths/scale)
                        self.assertEqual(arrows.cmin, 0)
                        self.assertAlmostEqual(arrows.cmax, np.max(lengths))
                        self.assertAlmostEqual(ax['vmax'], np.max(lengths)/scale)

                        # The data have the same extent in all directions
                        for coordinate in [extent.x, extent.y, extent.z]:
                            self.assertAlmostEqual(np.ptp(coordinate), xRes - 1)

                        # The same length is as long along each axis
                        scene = fig.layout[ax['sceneN']]
                        ratios = [np.ptp(axis.range)/scene.aspectratio[key] for key, axis in
                                  [('x', scene.xaxis), ('y', scene.yaxis), ('z', scene.zaxis)]]
                        np.testing.assert_allclose(ratios, ratios[0], rtol=0.02)

        fig, ax = bs.plot_vector_field(components, xlim=[0, 15])
        self.assertEqual(tuple(fig.layout[ax['sceneN']].xaxis.range), (0, 15))

    def test_2d_system_three_components_plotly_custom_limits(self):
        """Limits given by the user are kept."""
        bs = cf.BaseSystem(2, xRes=11, yRes=11, plot_lib='plotly')
        fig, ax = bs.plot_vector_field(np.ones([3] + bs.dims), zlim=[-2, 3])
        self.assertEqual(tuple(fig.layout[ax['sceneN']].zaxis.range), (-2, 3))

    def test_1d_system_plotly_custom_limits(self):
        """Limits given by the user are kept."""
        bs = cf.BaseSystem(1, xRes=11, plot_lib='plotly')
        fig, ax = bs.plot_vector_field(np.array([bs.x, bs.x]), ylim=[-2, 3])
        self.assertEqual(tuple(fig.layout[ax['sceneN']].yaxis.range), (-2, 3))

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