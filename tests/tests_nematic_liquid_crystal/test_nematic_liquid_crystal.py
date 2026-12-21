import unittest
import sys
import os

# Run 
# Adjust the path to import the comfit package
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '../../')))
import comfit as cf
import numpy as np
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


if __name__ == '__main__':
    unittest.main()
