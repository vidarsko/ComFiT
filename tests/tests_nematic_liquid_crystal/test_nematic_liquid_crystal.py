import unittest
import sys
import os

# Run 
# Adjust the path to import the comfit package
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '../../')))
import comfit as cf
import numpy as np
import plotly.graph_objects as go
import matplotlib.pyplot as plt

class TestNematicLiquidCrystal(unittest.TestCase):

    def test_init_with_dimension(self):
        """Test NematicLiquidCrystal initialization with a dimension parameter."""
        for dim in [1, 2, 3]:
            try:
                nlc = cf.NematicLiquidCrystal(dim)
                self.assertIsInstance(nlc, cf.NematicLiquidCrystal)
            except Exception as e:
                self.fail(f"Initialization failed with dimension {dim}: {e}")

    def test_no_flow_evolver(self):
        """Test the enm.evolve_nematic_no_flow"""
        nem = cf.NematicLiquidCrystal(2, xRes=13, yRes=4)
        np.random.seed(29618953)
        nem.conf_initial_condition_ordered(noise_strength=2)
        nem.evolve_nematic_no_flow(500)

        # Set the tolerance for approximation
        tolerance = 0.01

        # Check if nem.Q have approacjed the expected=
        S_0 = np.sqrt(nem.B)
        S,n = nem.calc_order_and_director()
        condition = np.allclose(S_0,S , atol=tolerance)
        self.assertTrue(condition, "Elements in nem.Q are not relaxed to the correct value")

    def test_no_flow_evolver_3D(self):
        for i in range(10):
            c = 2*np.random.rand()
            nem = cf.NematicLiquidCrystal(3, xRes=13, yRes=4,zRes=13,C = c)
            np.random.seed(29820894)
            nem.conf_initial_condition_ordered(noise_strength=2)

            nem.evolve_nematic_no_flow(300)


            # Set the tolerance for approximation
            tolerance = 0.01

            # Check if all elements in  are approximately 1
            S_0 =1/8* nem.C/nem.A + 1/2 * np.sqrt(nem.C**2 /(16*nem.A**2) + 3*nem.B)

            S, n = nem.calc_order_and_director()
            condition = np.allclose(S_0, S, atol=tolerance)
            self.assertTrue(condition, "Elements in nem.Q are not relaxed to the correct value")



    def test_nematic_evolver_with_defect_dipole(self):
        """Test the enm.evolve_nematic_no_flow"""
        nem = cf.NematicLiquidCrystal(2, xRes=31, yRes=31)
        nem.conf_insert_disclination_dipole(dipole_vector=[nem.xmax/3,0],
            dipole_position=nem.rmid)
        nem.evolve_nematic_no_flow(10)
        nem.evolve_nematic(1)
        Dnodes = nem.calc_disclination_nodes()

        self.assertEqual(len(Dnodes), 2, "Dipole nodes not found")

        # Create lists of the x and y positions of the nodes
        xpos = [node['position'][0] for node in Dnodes]
        ypos = [node['position'][1] for node in Dnodes]

        # Sort the lists according to xpos
        sorted_lists = sorted(zip(xpos, ypos))

        # Unzip the sorted lists
        xpos, ypos = zip(*sorted_lists)

        # Testing the position of the first node
        self.assertAlmostEqual(xpos[0], nem.xmax / 3, delta=1)
        self.assertAlmostEqual(ypos[0], nem.ymax / 2, delta=1)

        # Testing the position of the second node
        self.assertAlmostEqual(xpos[1], 2 * nem.xmax / 3, delta=1)
        self.assertAlmostEqual(ypos[1], nem.ymax / 2, delta=1)

    def test_disclination_velocity_translation_3D(self):
        """A rigidly translated Q must give back the translation velocity"""
        nem = cf.NematicLiquidCrystal(3, xRes=32, yRes=32, zRes=8, dx=1, dy=1, dz=1)
        velocity = [0.3, -0.2, 0]
        q = 2*np.pi/32

        def Q(t):
            a = 0.5*np.sin(q*(nem.x - velocity[0]*t)) + 0*nem.y + 0*nem.z
            b = 0.5*np.sin(q*(nem.y - velocity[1]*t)) + 0*nem.x + 0*nem.z
            return np.array([a + 1/6, b, 0*a, -a + 1/6, 0*a])

        delta_t = 1e-4
        nem.Q = Q(0)
        nem.Q_f = nem.fft(nem.Q)
        nodes = nem.calc_disclination_nodes(dt_Q=(Q(delta_t) - Q(-delta_t))/(2*delta_t))

        self.assertGreater(len(nodes), 0)
        for node in nodes:
            np.testing.assert_allclose(node['velocity'], velocity, atol=1e-5)

    def test_plot_field_velocity_and_director_colormaps(self):
        """The custom colormaps must work with matplotlib"""
        nem = cf.NematicLiquidCrystal(2, xRes=16, yRes=16, plot_lib='matplotlib')
        nem.conf_initial_condition_ordered(noise_strength=0.01)
        S, director = nem.calc_order_and_director()
        for colormap in ['viridis', 'bluewhitered', 'sunburst']:
            with self.subTest(colormap=colormap):
                nem.plot_field_velocity_and_director(S, np.full((2, 16, 16), 0.1), director, colormap=colormap)

    def test_plot_field_velocity_and_director(self):
        """The plot must work with both libraries, also when the library is only given in the call"""
        for default in ['plotly', 'matplotlib']:
            for given in [None, 'plotly', 'matplotlib']:
                with self.subTest(default=default, given=given):
                    # The grid is not square, and the axes are scaled with a0
                    nem = cf.NematicLiquidCrystal(2, xRes=16, yRes=12, plot_lib=default)
                    nem.a0 = 2
                    nem.conf_initial_condition_ordered(noise_strength=0.01)
                    S, director = nem.calc_order_and_director()
                    velocity = np.array([1 + 0*nem.x*nem.y, 0.1*nem.x + 0*nem.y])

                    kwargs = {} if given is None else {'plot_lib': given}
                    fig, ax = nem.plot_field_velocity_and_director(S, velocity, director, **kwargs)

                    if (given or default) == 'plotly':
                        self.assertIsInstance(fig, go.Figure)
                        self.assertEqual([trace.type for trace in fig.data if trace.type == 'heatmap'], ['heatmap'])
                    else:
                        self.assertIsInstance(fig, plt.Figure)
                        self.assertLessEqual(ax.get_xlim()[1], 8)
                        self.assertLessEqual(ax.collections[-1].get_offsets()[:, 0].max(), 7.5)
                        plt.close(fig)

    def test_plot_field_velocity_and_director_segments_plotly(self):
        """The line segments must lie along the director, centered at the grid points"""
        nem = cf.NematicLiquidCrystal(2, xRes=16, yRes=12, plot_lib='plotly')
        angle = 0.1*nem.x + 0.05*nem.y
        director = [np.cos(angle), np.sin(angle)]
        fig, ax = nem.plot_field_velocity_and_director(angle, np.zeros((2, 16, 12)), director, spacing=3)

        segments = fig.data[-1]
        x, y = np.reshape(segments.x, (-1, 3)), np.reshape(segments.y, (-1, 3))
        np.testing.assert_allclose((x[:, 0] + x[:, 1])/2, np.repeat(np.arange(0, 16, 3), 4), atol=1e-12)
        np.testing.assert_allclose((y[:, 0] + y[:, 1])/2, np.tile(np.arange(0, 12, 3), 6), atol=1e-12)
        np.testing.assert_allclose(np.arctan2(y[:, 1] - y[:, 0], x[:, 1] - x[:, 0]), angle[::3, ::3].flatten())

    def test_plot_field_velocity_and_director_in_subplots(self):
        for plot_lib in ['plotly', 'matplotlib']:
            with self.subTest(plot_lib=plot_lib):
                nem = cf.NematicLiquidCrystal(2, xRes=16, yRes=16, plot_lib=plot_lib)
                nem.conf_initial_condition_ordered(noise_strength=0.01)
                S, director = nem.calc_order_and_director()
                fig, axs = nem.plot_subplots(1, 2)
                for ax in axs:
                    returned_fig, _ = nem.plot_field_velocity_and_director(S, np.full((2, 16, 16), 0.1), director,
                                                                           fig=fig, ax=ax)
                    self.assertIs(returned_fig, fig)
                if plot_lib == 'plotly':
                    # All traces, the streamlines and the director included, are divided between the subplots
                    axes = [trace.xaxis for trace in fig.data if trace.showlegend is False and trace.mode == 'lines']
                    self.assertEqual(len(axes), 4)
                    self.assertEqual(axes[0], axes[1])
                    self.assertEqual(axes[2], axes[3])
                    self.assertNotEqual(axes[0], axes[2])
                else:
                    self.assertTrue(all(len(ax.collections) > 1 for ax in axs))
                    plt.close(fig)

    def test_plot_field_velocity_and_director_3D(self):
        nem = cf.NematicLiquidCrystal(3, xRes=8, yRes=8, zRes=8)
        field = np.zeros(nem.dims)
        for plot_lib in ['plotly', 'matplotlib']:
            with self.assertRaises(Exception):
                nem.plot_field_velocity_and_director(field, [field]*3, [field]*3, plot_lib=plot_lib)

    def test_energy_dissipation(self):
        """Without activity, the free energy must decrease exactly as fast as the rotational diffusion, friction
        and viscosity dissipate it. This only holds if the passive stress is right."""
        for dim, C in [(2, 0), (3, 0), (3, 0.7)]:
            with self.subTest(dim=dim, C=C):
                resolution = {'xRes': 24, 'yRes': 24, 'zRes': 24} if dim == 3 else {'xRes': 32, 'yRes': 32}
                nem = cf.NematicLiquidCrystal(dim, **resolution, alpha=0, K=1.3, A=0.8, B=1.1, C=C,
                                              gamma=1.7, eta=0.6, Gamma=0.2)
                nem.conf_initial_condition_ordered(noise_strength=0)

                # A smooth, random perturbation
                noise = np.random.default_rng(1).normal(size=nem.Q.shape)
                Q = nem.Q + 3*np.real(nem.ifft(np.exp(-4*nem.calc_k2())*nem.fft(noise)))

                def tensor(T):
                    return np.array([[nem.get_component_from_symmetric_traceless_tensor(T, i, j)
                                      for j in range(dim)] for i in range(dim)])

                def free_energy(Q):
                    Q_ij = tensor(Q)
                    Q2 = np.einsum('ij...,ji...->...', Q_ij, Q_ij)
                    Q3 = np.einsum('ij...,jk...,ki...->...', Q_ij, Q_ij, Q_ij)
                    grad2 = sum((np.real(nem.ifft(1j*k*nem.fft(Q_ij)))**2).sum(axis=(0, 1)) for k in nem.k)
                    return np.sum(nem.K/2*grad2 - nem.A/2*(nem.B*Q2 - Q2**2) - C/3*Q3)*nem.dV

                # The time derivative of Q. This also updates the velocity
                nonlinear_f = nem.calc_nonlinear_evolution_function_f(Q, 0)
                dt_Q = np.real(nem.ifft((nem.A*nem.B - nem.K*nem.k2)/nem.gamma*nem.fft(Q) + nonlinear_f))
                h = 1e-4
                dt_F = (free_energy(Q + h*dt_Q) - free_energy(Q - h*dt_Q))/(2*h)

                H = tensor(np.real(nem.calc_molecular_field(Q)))
                rotational = np.sum(H**2)*nem.dV/nem.gamma
                viscous = np.sum(nem.u*np.real(nem.ifft((nem.Gamma + nem.eta*nem.k2)*nem.u_f)))*nem.dV

                np.testing.assert_allclose(-dt_F - rotational, viscous, rtol=1e-3)


if __name__ == '__main__':
    unittest.main()
