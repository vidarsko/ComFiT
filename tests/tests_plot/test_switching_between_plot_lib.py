import unittest
import sys
import os
import numpy as np

import matplotlib
import plotly.graph_objects as go

# Run
# Adjust the path to import the comfit package 
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '../../')))
import comfit as cf

class TestSwitchingBetweenPlotLib(unittest.TestCase):
    def setUp(self):
        """Initialize the BaseSystem object for testing."""
        self.system1D = cf.BaseSystem(1, xRes=20)
        self.system2D = cf.BaseSystem(2, xRes=20, yRes=20)
        self.system3D = cf.BaseSystem(3, xRes=10, yRes=10, zRes=10)

    def tearDown(self):
        import matplotlib.pyplot as plt
        plt.close('all')

    def test_plot_field_1d(self):
        # Test 1D field
        field = (np.random.rand(self.system1D.xRes))

        # Single plots
        self.system1D.plot_lib = 'matplotlib'
        fig, ax = self.system1D.plot_field(field)
        self.assertIsInstance(fig, matplotlib.figure.Figure)
        self.assertIsInstance(ax, matplotlib.axes.Axes)

        self.system1D.plot_lib = 'plotly'
        fig, ax = self.system1D.plot_field(field)
        self.assertIsInstance(fig, go.Figure)

        # Subplots
        nrows = 2
        ncols = 3

        self.system1D.plot_lib = 'matplotlib'
        fig, axs = self.system1D.plot_subplots(nrows, ncols)
        for i in range(nrows):
            for j in range(ncols):
                fig, ax = self.system1D.plot_field(field, fig=fig, ax=axs[i][j])
        self.assertIsInstance(fig, matplotlib.figure.Figure)
        self.assertIsInstance(axs, np.ndarray)

        self.system1D.plot_lib = 'plotly'
        fig, axs = self.system1D.plot_subplots(nrows, ncols)
        for i in range(nrows):
            for j in range(ncols):
                fig, ax = self.system1D.plot_field(field, fig=fig, ax=axs[i][j])
        self.assertIsInstance(fig, go.Figure)

    def test_plot_field_2d(self):
        # Test 2D field
        field = (np.random.rand(self.system2D.xRes, self.system2D.yRes))

        # Single plots
        self.system2D.plot_lib = 'matplotlib'
        fig, ax = self.system2D.plot_field(field)
        self.assertIsInstance(fig, matplotlib.figure.Figure)
        self.assertIsInstance(ax, matplotlib.axes.Axes)

        self.system2D.plot_lib = 'plotly'
        fig, ax = self.system2D.plot_field(field)
        self.assertIsInstance(fig, go.Figure)

        # Subplots
        nrows = 2
        ncols = 3

        self.system2D.plot_lib = 'matplotlib'
        fig, axs = self.system2D.plot_subplots(nrows, ncols)
        for i in range(nrows):
            for j in range(ncols):
                fig, ax = self.system2D.plot_field(field, fig=fig, ax=axs[i][j])
        self.assertIsInstance(fig, matplotlib.figure.Figure)
        self.assertIsInstance(axs, np.ndarray)

        self.system2D.plot_lib = 'plotly'
        fig, axs = self.system2D.plot_subplots(nrows, ncols)
        for i in range(nrows):
            for j in range(ncols):
                fig, ax = self.system2D.plot_field(field, fig=fig, ax=axs[i][j])
        self.assertIsInstance(fig, go.Figure)


    def test_plot_field_3d(self):
        # Test 3D field
        field = (np.random.rand(self.system3D.xRes, self.system3D.yRes, self.system3D.zRes))

        # Single plots
        self.system3D.plot_lib = 'matplotlib'
        fig, ax = self.system3D.plot_field(field)
        self.assertIsInstance(fig, matplotlib.figure.Figure)
        self.assertIsInstance(ax, matplotlib.axes.Axes)

        self.system3D.plot_lib = 'plotly'
        fig, ax = self.system3D.plot_field(field)
        self.assertIsInstance(fig, go.Figure)

        # Subplots
        nrows = 2
        ncols = 3

        self.system3D.plot_lib = 'matplotlib'
        fig, axs = self.system3D.plot_subplots(nrows, ncols)
        for i in range(nrows):
            for j in range(ncols):
                fig, ax = self.system3D.plot_field(field, fig=fig, ax=axs[i][j])
        self.assertIsInstance(fig, matplotlib.figure.Figure)
        self.assertIsInstance(axs, np.ndarray)

        self.system3D.plot_lib = 'plotly'
        fig, axs = self.system3D.plot_subplots(nrows, ncols)
        for i in range(nrows):
            for j in range(ncols):
                fig, ax = self.system3D.plot_field(field, fig=fig, ax=axs[i][j])
        self.assertIsInstance(fig, go.Figure)


    def test_several_plots_in_the_same_3d_axes_matplotlib(self):
        """A new plot in the same 3D axes does not remove the first one."""
        bs = self.system3D
        bs.plot_lib = 'matplotlib'
        field = np.exp(-(bs.x**2 + bs.y**2 + bs.z**2)/20)
        psi = field*np.exp(1j*bs.x)
        vector_field = np.array([field, field, field])
        plots = {
            'plot_field': lambda **kwargs: bs.plot_field(field, **kwargs),
            'plot_field_in_plane': lambda **kwargs: bs.plot_field_in_plane(field, **kwargs),
            'plot_complex_field': lambda **kwargs: bs.plot_complex_field(psi, **kwargs),
            'plot_complex_field_in_plane': lambda **kwargs: bs.plot_complex_field_in_plane(psi, **kwargs),
            'plot_angle_field': lambda **kwargs: bs.plot_angle_field(np.angle(psi), **kwargs),
            'plot_vector_field': lambda **kwargs: bs.plot_vector_field(vector_field, spacing=3, **kwargs),
            'plot_vector_field_in_plane': lambda **kwargs: bs.plot_vector_field_in_plane(vector_field, spacing=3, **kwargs),
        }
        fig, ax = plots['plot_field']()
        for name, plot in plots.items():
            with self.subTest(plot=name):
                before = list(ax.collections)
                _, new_ax = plot(fig=fig, ax=ax)
                self.assertIs(new_ax, ax)
                self.assertIn(ax, fig.axes)
                self.assertEqual(list(ax.collections)[:len(before)], before)
                self.assertGreater(len(ax.collections), len(before))

        # 2D axes are still replaced by 3D axes
        fig, axs = bs.plot_subplots(1, 2)
        _, new_ax = bs.plot_field(field, fig=fig, ax=axs[1])
        self.assertEqual(new_ax.name, '3d')
        self.assertNotIn(axs[1], fig.axes)

    def test_plot_lib_given_in_the_call(self):
        """plot_lib in the call is used instead of the default, in subplots as well"""
        figure_types = {'matplotlib': matplotlib.figure.Figure, 'plotly': go.Figure}
        for default, given in [('plotly', 'matplotlib'), ('matplotlib', 'plotly')]:
            for bs in [self.system2D, self.system3D]:
                bs.plot_lib = default
                field = np.exp(-bs.calc_distance_squared_to_point(bs.rmid)/20)
                psi = field*np.exp(1j*bs.x)
                plots = {'plot_field': field, 'plot_complex_field': psi, 'plot_angle_field': np.angle(psi),
                         'plot_vector_field': np.array([field]*bs.dim)}
                if bs.dim == 3:
                    plots.update({name + '_in_plane': plots[name] for name in list(plots)})

                for name, data in plots.items():
                    with self.subTest(default=default, given=given, dim=bs.dim, plot=name):
                        fig, axs = bs.plot_subplots(1, 2, plot_lib=given)
                        self.assertIsInstance(fig, figure_types[given])
                        self.assertEqual(len(axs), 2)
                        for ax in axs:
                            new_fig, _ = getattr(bs, name)(data, fig=fig, ax=ax, plot_lib=given)
                            self.assertIs(new_fig, fig)
                        matplotlib.pyplot.close('all')


if __name__ == '__main__':
    unittest.main()
