import unittest
import sys
import os

# Run 
# Adjust the path to import the comfit package 
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '../../')))
import comfit as cf
import numpy as np
import matplotlib.pyplot as plt

class TestBoseEinsteinCondensate(unittest.TestCase):
    def test_init_with_dimension(self):
        """Test BoseEinsteinCondensate initialization with a dimension parameter."""
        for dim in [1, 2, 3]:
            try:
                bec = cf.BoseEinsteinCondensate(dim)
                self.assertIsInstance(bec, cf.BoseEinsteinCondensate)
            except Exception as e:
                self.fail(f"Initialization failed with dimension {dim}: {e}")

    def test_dGPE_relaxer(self):
        """Test the dGPE relaxer."""
        bec = cf.BoseEinsteinCondensate(2,xRes=23,yRes=14)
        np.random.seed(29160566)
        bec.conf_initial_condition_disordered()
        bec.evolve_relax(1000)

        # Set the tolerance for approximation
        tolerance = 0.01

        # Check if all elements in bec.psi are approximately 1
        condition = np.allclose(abs(bec.psi), 1, atol=tolerance)
        self.assertTrue(condition, "Elements in bec.psi are not approximately 1")

    def test_vortex_tracker_2D(self):
        bec = cf.BoseEinsteinCondensate(2,xRes=31,yRes=31)
        bec.conf_insert_vortex_dipole(
            dipole_vector=[bec.xmax/3,0],
            dipole_position=bec.rmid)
        bec.evolve_relax(100)
        Dnodes = bec.calc_vortex_nodes()

        # Testing the number of nodes
        self.assertEqual(len(Dnodes),2,"Dipole nodes not found")

        # Create lists of the x and y positions of the nodes
        xpos = [node['position'][0] for node in Dnodes]
        ypos = [node['position'][1] for node in Dnodes]

        # Sort the lists according to xpos
        sorted_lists = sorted(zip(xpos, ypos))

        # Unzip the sorted lists
        xpos, ypos = zip(*sorted_lists)
        
        # Testing the position of the first node
        self.assertAlmostEqual(xpos[0],bec.xmax/3,delta=1)
        self.assertAlmostEqual(ypos[0],bec.ymax/2,delta=1)

        # Testing the position of the second node
        self.assertAlmostEqual(xpos[1],2*bec.xmax/3,delta=1)
        self.assertAlmostEqual(ypos[1],bec.ymax/2,delta=1)

    def test_vortex_tracker_3D(self):
        bec = cf.BoseEinsteinCondensate(3,xRes=31, yRes=31, zRes=31)
        # Set the plane equation
        a = 0.2
        b = 0.3
        c = 0.5
        
        # Insert a vortex ring
        bec.conf_insert_vortex_ring(
            normal_vector=[a,b,c],
            position=bec.rmid, 
            radius=bec.xmax/3)
        
        # Relax the system
        bec.evolve_relax(100)
        Dnodes = bec.calc_vortex_nodes()
        
        #Check that there are nodes
        self.assertGreater(len(Dnodes),0,"Vortex nodes not found")

        #Check that all the nodes belong to the correct plane
        for node in Dnodes:
            # Calculate the plane equation
            plane_equation = a*(node['position'][0]-bec.rmid[0]) \
                            + b*(node['position'][1]-bec.rmid[1]) \
                            + c*(node['position'][2]-bec.rmid[2])

            # Check if the plane equation is zero
            self.assertAlmostEqual(plane_equation,0,delta=0.5)

    def test_psi_component_axis(self):
        """bec.psi always carries a leading component axis of size 1
        (no multi-component mode exists for this model), and dt_psi fed
        into calc_vortex_nodes must be bare-shaped (i.e. derived from
        bec.psi[0], not bec.psi) for the shared defect-tracking pipeline
        to work."""
        bec = cf.BoseEinsteinCondensate(2, xRes=31, yRes=31)

        bec.conf_initial_condition_disordered()
        self.assertEqual(bec.psi.shape, (1, bec.xRes, bec.yRes))
        self.assertEqual(bec.psi_f.shape, bec.psi.shape)

        # conf_insert_vortex_dipole lazily initializes via
        # conf_initial_condition_thomas_fermi when self.psi is None; use a
        # fresh instance so the dipole is inserted into a clean condensate
        # (matching test_vortex_tracker_2D) rather than the noisy state above.
        bec2 = cf.BoseEinsteinCondensate(2, xRes=31, yRes=31)
        bec2.conf_insert_vortex_dipole(dipole_vector=[bec2.xmax/3, 0], dipole_position=bec2.rmid)
        self.assertEqual(bec2.psi.shape, (1, bec2.xRes, bec2.yRes))

        psi_prev = bec2.psi[0].copy()
        bec2.evolve_relax(100)
        dt_psi = (bec2.psi[0] - psi_prev) / (100 * bec2.dt)

        # This must not raise (a leading-axis dt_psi would break the
        # boolean-mask indexing inside calc_defect_velocity_field).
        nodes = bec2.calc_vortex_nodes(dt_psi)
        self.assertEqual(len(nodes), 2)
        for node in nodes:
            self.assertEqual(len(node['velocity']), 2)

    def test_calc_force_on_external_potential(self):
        """The force must equal the integral of |psi|^2 grad(V_ext)"""
        bec = cf.BoseEinsteinCondensate(2, xRes=64, yRes=64, dx=1, dy=1)
        V_ext = np.exp(-((bec.x - 32)**2 + (bec.y - 30)**2)/40)
        bec.conf_external_potential(V_ext)
        density = 1 + 0.3*np.exp(-((bec.x - 36)**2 + (bec.y - 27)**2)/50)
        bec.psi = np.array([np.sqrt(density) + 0j])
        bec.psi_f = bec.fft(bec.psi)

        # Analytical gradient of the Gaussian potential
        expected = [np.sum(density*(-(bec.x - 32)/20)*V_ext), np.sum(density*(-(bec.y - 30)/20)*V_ext)]
        np.testing.assert_allclose(bec.calc_force_on_external_potential(), expected, rtol=1e-4)

    def test_calc_vortex_density_singular(self):
        """The singular density must integrate to nearly unit charge per vortex"""
        bec = cf.BoseEinsteinCondensate(2, xRes=61, yRes=61, dx=1, dy=1)
        bec.conf_insert_vortex_dipole(dipole_vector=[30, 0], dipole_position=bec.rmid)
        bec.evolve_relax(100)
        rho = bec.calc_vortex_density_singular()

        # The Gaussian delta function has width 1/2 and abs(psi) <= 1, which
        # limits the charge to 1 - exp(-2) = 0.865
        charge = np.sum(np.abs(rho))*bec.dV/2
        self.assertAlmostEqual(charge, 1 - np.exp(-2), delta=0.02)

        # Must also run in 3D, where the density is a vector field
        bec = cf.BoseEinsteinCondensate(3, xRes=15, yRes=15, zRes=15)
        bec.conf_initial_condition_disordered()
        self.assertEqual(bec.calc_vortex_density_singular().shape, (3, 15, 15, 15))

    def test_conf_external_potential_additive(self):
        bec = cf.BoseEinsteinCondensate(1, xRes=31)
        trap = 0.01 * (bec.x - bec.xmid)**2

        bec.conf_external_potential(0.1, additive=True)  # Added to the default potential, zero
        self.assertAlmostEqual(bec.V_ext(0), 0.1)

        bec.conf_external_potential(trap, additive=True)
        bec.conf_external_potential(lambda t: 0.2 * t, additive=True)
        np.testing.assert_allclose(bec.V_ext(0), 0.1 + trap)
        np.testing.assert_allclose(bec.V_ext(3), 0.1 + trap + 0.6)

        # The sum gives the same evolution as the same potential given at once
        reference = cf.BoseEinsteinCondensate(1, xRes=31)
        reference.conf_external_potential(lambda t: 0.1 + trap + 0.2 * t)
        for system in (bec, reference):
            system.conf_initial_condition_thomas_fermi()
            system.evolve_dGPE(5)
        np.testing.assert_allclose(bec.psi, reference.psi)

        # Without additive, the potential is replaced
        bec.conf_external_potential(0.3)
        self.assertAlmostEqual(bec.V_ext(0), 0.3)


if __name__ == '__main__':
    unittest.main()
