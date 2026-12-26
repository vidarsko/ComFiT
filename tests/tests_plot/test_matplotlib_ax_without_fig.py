import unittest
import sys
import os

# Run the tests with the comfit version in the repository
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '../..')))
import comfit as cf
import matplotlib.pyplot as plt
import numpy as np


class TestMatplotlibAxWithoutFig(unittest.TestCase):
    """When only ax is given, the plot must be made in the figure that ax belongs to"""

    def setUp(self):
        plt.close('all')

    def tearDown(self):
        plt.close('all')

    def check(self, dim, function_name, *args, **kwargs):
        bs = kwargs.pop('system')
        with self.subTest(dim=dim, function=function_name):
            plt.close('all')
            myfig, axs = plt.subplots(1, 2, subplot_kw={'projection': '3d'} if dim == 3 else {})
            # Another figure is the current one
            other_fig = plt.figure()

            fig, ax = getattr(bs, function_name)(*args, ax=axs[0], **kwargs)

            self.assertIs(fig, myfig)
            self.assertIs(ax.figure, myfig)
            self.assertEqual(plt.get_fignums(), [myfig.number, other_fig.number])
            self.assertEqual(other_fig.get_axes(), [])

    def test_plot_functions(self):
        for dim in [1, 2, 3]:
            bs = cf.BaseSystem(dim, xRes=9, yRes=9, zRes=9, plot_lib='matplotlib')
            r2 = bs.calc_distance_squared_to_point(bs.rmid if dim > 1 else bs.xmid)
            field = np.exp(-r2/9)
            complex_field = field*np.exp(1j*bs.x)
            vector_field = np.array([field]*dim)

            self.check(dim, 'plot_field', field, system=bs)
            self.check(dim, 'plot_complex_field', complex_field, system=bs)
            self.check(dim, 'plot_angle_field', np.angle(complex_field), system=bs)
            self.check(dim, 'plot_vector_field', vector_field, system=bs)
            if dim == 3:
                self.check(dim, 'plot_field_in_plane', field, system=bs)
                self.check(dim, 'plot_complex_field_in_plane', complex_field, system=bs)
                self.check(dim, 'plot_angle_field_in_plane', np.angle(complex_field), system=bs)
                self.check(dim, 'plot_vector_field_in_plane', vector_field, system=bs)

    def test_plot_nodes(self):
        bec = cf.BoseEinsteinCondensate(2, xRes=31, yRes=31, plot_lib='matplotlib')
        bec.conf_insert_vortex_dipole()
        nodes = bec.calc_vortex_nodes()
        self.assertEqual(len(nodes), 2)
        self.check(2, 'plot_nodes', nodes, system=bec)
        self.check(2, 'plot_nodes', [], system=bec)

    def test_plot_field_velocity_and_director(self):
        nem = cf.NematicLiquidCrystal(2, xRes=16, yRes=16, plot_lib='matplotlib')
        nem.conf_initial_condition_ordered()
        S, director = nem.calc_order_and_director()
        self.check(2, 'plot_field_velocity_and_director', S, np.ones((2, 16, 16)), director, system=nem)

    def test_without_ax(self):
        """Without ax, a new figure is made"""
        bs = cf.BaseSystem(2, xRes=9, yRes=9, plot_lib='matplotlib')
        other_fig = plt.figure()
        fig, ax = bs.plot_field(bs.x + bs.y)
        self.assertIsNot(fig, other_fig)
        self.assertIs(ax.figure, fig)
        self.assertEqual(len(plt.get_fignums()), 2)

    def test_plot_nodes_keeps_existing_plots(self):
        """Without ax, plot_nodes must not remove what is already plotted"""
        bec2 = cf.BoseEinsteinCondensate(2, xRes=31, yRes=31, plot_lib='matplotlib')
        bec2.conf_insert_vortex_dipole()
        bec3 = cf.BoseEinsteinCondensate(3, xRes=21, yRes=21, zRes=21, plot_lib='matplotlib')
        bec3.conf_insert_vortex_ring()
        for bec in [bec2, bec3]:
            bec.evolve_relax(10)  # Makes the vortex cores
            nodes = bec.calc_vortex_nodes()
            self.assertGreater(len(nodes), 0)

            with self.subTest(dim=bec.dim, given='nothing'):
                field_fig, field_ax = bec.plot_field(abs(bec.psi))
                fig, ax = bec.plot_nodes(nodes)
                self.assertIsNot(fig, field_fig)
                self.assertIs(ax.figure, fig)
                self.assertIn(field_ax, field_fig.get_axes())

            with self.subTest(dim=bec.dim, given='fig'):
                field_fig, field_ax = bec.plot_field(abs(bec.psi))
                fig, ax = bec.plot_nodes(nodes, fig=field_fig)
                self.assertIs(fig, field_fig)
                self.assertIsNot(ax, field_ax)
                self.assertIn(field_ax, field_fig.get_axes())

            with self.subTest(dim=bec.dim, given='ax'):
                field_fig, field_ax = bec.plot_field(abs(bec.psi))
                fig, ax = bec.plot_nodes(nodes, ax=field_ax)
                self.assertIs(ax, field_ax)


if __name__ == '__main__':
    unittest.main()
