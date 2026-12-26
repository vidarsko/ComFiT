import copy
import unittest
import sys
import os

# Run 
# Adjust the path to import the comfit package
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '../../')))
import comfit as cf
import matplotlib.pyplot as plt
import numpy as np


class TestPhaseFieldCrystal(unittest.TestCase):

    def test_phase_field_crystal_2d_triangular_init(self):
        """Test PhaseFieldCrystal2DTriangular initialization with nx=ny=1."""
        try:
            pfc1d = cf.PhaseFieldCrystal2DTriangular(1, 1)
            self.assertIsInstance(pfc1d, cf.PhaseFieldCrystal2DTriangular)
        except Exception as e:
            self.fail(f"Initialization of PhaseFieldCrystal1DPeriodic failed: {e}")

    def test_phase_field_crystal_2d_triangular_init_with_params(self):
        """Test PhaseFieldCrystal2DTriangular initialization with different parameters."""
        params = [
            {'nx': 11, 'ny': 14, 'dt': 0.1},
            {'nx': 32, 'ny': 32, 'dt': 0.3},
            # Add more parameter combinations as needed
        ]
        for p in params:
            with self.subTest(p=p):
                try:
                    pfc = cf.PhaseFieldCrystal2DTriangular(**p)
                    self.assertIsInstance(pfc, cf.PhaseFieldCrystal2DTriangular)
                except Exception as e:
                    self.fail(f"Initialization failed with parameters {p}: {e}")

    # Add similar test methods for other subclasses like PhaseFieldCrystal2DTriangular, etc.

    ## 2D triangular tests

    def test_phase_field_crystal_2d_triangular_evolve_PFC_with_dislocation_dipole(self):
        """Test PhaseFieldCrystal2DTriangular calc_amplitudes_with_dislocation_dipole."""
        pfc = cf.PhaseFieldCrystal2DTriangular(21, 14)
        eta = pfc.calc_amplitudes_with_dislocation_dipole()
        pfc.conf_PFC_from_amplitudes(eta)
        pfc.evolve_PFC(200)

        # Check if pfc.psi is real-valued
        self.assertTrue(np.isrealobj(pfc.psi), "pfc.psi contains complex values.")

        # Check if pfc.psi does not contain NaN values
        self.assertFalse(np.any(np.isnan(pfc.psi)), "pfc.psi contains NaN values.")

    def test_phase_field_crystal_2d_triangular_single_dislocation(self):
        """The dislocation is in the middle of the system by default, and has the right Burgers vector."""
        pfc = cf.PhaseFieldCrystal2DTriangular(21, 12)
        eta0 = pfc.eta0.copy()

        for dislocation_type in range(1, 4):
            with self.subTest(dislocation_type=dislocation_type):
                pfc.conf_PFC_from_amplitudes(pfc.calc_amplitudes_with_dislocation(dislocation_type=dislocation_type))
                pfc.evolve_PFC(100)

                # There are also defects at the edges, since a single dislocation is not periodic
                nodes = [node for node in pfc.calc_dislocation_nodes()
                         if np.linalg.norm(np.array(node['position']) - pfc.rmid) < 5*pfc.a0]
                self.assertEqual(len(nodes), 1)
                self.assertLess(np.linalg.norm(np.array(nodes[0]['position']) - pfc.rmid), pfc.a0)
                np.testing.assert_allclose(nodes[0]['Burgers_vector'], pfc.a[dislocation_type-1])

        np.testing.assert_array_equal(pfc.eta0, eta0)

    def test_amplitudes_with_several_dislocations(self):
        """Dislocations can be added to given amplitudes, which are not changed."""
        pfc = cf.PhaseFieldCrystal2DTriangular(6, 4)
        pfc3D = cf.PhaseFieldCrystal3DBodyCenteredCubic(3, 3, 3)
        for name, system, insert in [('single', pfc, pfc.calc_amplitudes_with_dislocation),
                                     ('dipole', pfc, pfc.calc_amplitudes_with_dislocation_dipole),
                                     ('ring', pfc3D, pfc3D.calc_amplitudes_with_dislocation_ring)]:
            with self.subTest(name):
                first = insert(dislocation_type=1)
                first_copy = first.copy()
                both = insert(eta=first, dislocation_type=2)
                np.testing.assert_array_equal(first, first_copy)

                eta0 = system.eta0.reshape([-1] + [1]*system.dim)
                np.testing.assert_allclose(both, first*insert(dislocation_type=2)/eta0)

                # One constant per mode is also allowed
                np.testing.assert_allclose(insert(eta=system.eta0), first)

    def test_two_dislocation_rings(self):
        """Two rings with different Burgers vectors, given by numpy arrays as positions."""
        pfc = cf.PhaseFieldCrystal3DBodyCenteredCubic(13, 13, 13)
        rmid = np.array(pfc.rmid)
        offset = np.array([0, 0, 3*pfc.a0])
        eta = pfc.calc_amplitudes_with_dislocation_ring(position=rmid - offset, radius=3*pfc.a0, dislocation_type=1)
        eta = pfc.calc_amplitudes_with_dislocation_ring(eta=eta, position=rmid + offset, radius=3*pfc.a0,
                                                        dislocation_type=2)
        pfc.conf_PFC_from_amplitudes(eta)
        pfc.evolve_PFC(20)

        types = set()
        for node in pfc.calc_dislocation_nodes():
            dislocation_type = 1 if node['position'][2] < rmid[2] else 2
            types.add(dislocation_type)
            expected_z = rmid[2] + (offset[2] if dislocation_type == 2 else -offset[2])
            self.assertAlmostEqual(node['position'][2], expected_z, delta=0.5*pfc.a0)
            np.testing.assert_allclose(node['Burgers_vector'], pfc.a[dislocation_type-1])
        self.assertEqual(types, {1, 2})

    def test_phase_field_crystal_2d_triangular_initial_amplitudes(self):

        params = [
            {'nx': 1, 'ny': 1, 'r': -0.1, 't': 0, 'v': 1, 'psi0': -0.1},
            {'nx': 1, 'ny': 1, 'r': -0.2, 't': 0, 'v': 1, 'psi0': -0.2},
            {'nx': 1, 'ny': 1, 'r': -0.3, 't': 0, 'v': 1, 'psi0': -0.3},
            # Add more parameter combinations as needed
        ]

        # The following values were calculated using the legacy PFC matlab code from Vidars PhD
        As = [0.091180521680209,
              0.123266639978645,
              0.134833147735479]

        for p, A in zip(params, As):
            with self.subTest(p=p):
                try:
                    pfc = cf.PhaseFieldCrystal2DTriangular(**p)
                    pfc.conf_PFC_from_amplitudes()
                    self.assertAlmostEqual(pfc.A_proto, A, places=5)
                except Exception as e:
                    self.fail(f"PFC Triangular amplitude calculation failed with {p}: {e}")

    def test_phase_field_crystal_2d_triangular_identify_dislocations(self):
        
        # Positions of the dislocations

        for dislocation_type in [1,2,3]:
            try:
                # Initialize PFC
                pfc = cf.PhaseFieldCrystal2DTriangular(21, 14)
                x1=pfc.xmax/3 
                y1=pfc.ymax/2
                x2=2*pfc.xmax/3
                y2=pfc.ymax/2

                eta = pfc.calc_amplitudes_with_dislocation_dipole(
                    dislocation_type=1,
                    x1=x1, y1=y1,
                    x2=x2, y2=y2)
                pfc.conf_PFC_from_amplitudes(eta)
                pfc.evolve_PFC(100)
                dislocation_nodes = pfc.calc_dislocation_nodes()

                # Check if there are two dislocations
                self.assertEqual(len(dislocation_nodes),2)
                
                # Check if the dislocations are correct
                for dislocation in dislocation_nodes:
                    self.assertEqual(np.linalg.norm(dislocation['Burgers_vector']), pfc.a0)
                    if (dislocation['Burgers_vector'] == -pfc.a[dislocation_type-1]).all():
                        self.assertAlmostEqual(dislocation['position'][0],x1,delta=pfc.a0)
                        self.assertAlmostEqual(dislocation['position'][1],y1,delta=pfc.a0)

                    elif (dislocation['Burgers_vector'] == pfc.a[dislocation_type-1]).all():
                        self.assertAlmostEqual(dislocation['position'][0],x2,delta=pfc.a0)
                        self.assertAlmostEqual(dislocation['position'][1],y2,delta=pfc.a0)

            except Exception as e:
                self.fail(f"PFC Triangular dislocation identification failed with dislocation type {dislocation_type}: {e}")

    def test_phase_field_crystal_2d_triangular_mech_eq_dislocation_annihilation(self):
        pfc = cf.PhaseFieldCrystal2DTriangular(31, 16)
        x1=pfc.xmax/3 
        y1=pfc.ymax/2
        x2=2*pfc.xmax/3
        y2=pfc.ymax/2

        eta = pfc.calc_amplitudes_with_dislocation_dipole(
            dislocation_type=1,
            x1=x1, y1=y1,
            x2=x2, y2=y2)
        pfc.conf_PFC_from_amplitudes(eta)
        pfc.evolve_PFC(100)

        # Check if there are two dislocations
        dislocation_nodes = pfc.calc_dislocation_nodes()
        self.assertEqual(len(dislocation_nodes),2)

        pfc.evolve_PFC_mechanical_equilibrium(350,delta_t=1)

        # Check that the dislocations have annihilated
        dislocation_nodes = pfc.calc_dislocation_nodes()
        self.assertEqual(len(dislocation_nodes),0)

    def test_phase_field_crystal_2d_triangular_psi_component_axis(self):
        """pfc.psi always carries a leading component axis (issue #36):
        shape[0]==1 for the classical PFC, extended to 1+dim once
        evolve_PFC_hydrodynamic is called, and preserved (velocity reset to
        zero) across a later conf_PFC_from_amplitudes call."""
        pfc = cf.PhaseFieldCrystal2DTriangular(11, 14)
        pfc.conf_PFC_from_amplitudes()

        self.assertEqual(pfc.psi.shape[0], 1)
        self.assertEqual(pfc.psi.shape, (1,) + tuple(pfc.dims))
        self.assertEqual(pfc.psi_f.shape, pfc.psi.shape)

        pfc.evolve_PFC_hydrodynamic(5)

        self.assertEqual(pfc.psi.shape[0], 1 + pfc.dim)
        self.assertEqual(pfc.psi_f.shape, pfc.psi.shape)
        self.assertTrue(np.isrealobj(pfc.psi))
        self.assertFalse(np.any(np.isnan(pfc.psi)))

        # calc_free_energy should only see the density component, not the
        # velocity field stacked in psi[1:].
        free_energy = pfc.calc_free_energy()
        self.assertFalse(np.isnan(free_energy))

        # Reconfiguring the density should preserve the velocity-field
        # component count (reset to zero), not silently drop it.
        pfc.conf_PFC_from_amplitudes()
        self.assertEqual(pfc.psi.shape[0], 1 + pfc.dim)
        for i in range(1, pfc.psi.shape[0]):
            self.assertTrue(np.all(pfc.psi[i] == 0))

    def test_phase_field_crystal_distortion_keeps_limits_at_period(self):
        """xmax - xmin equals size_x and the last grid point is xmax - dx, both
        after construction and after a further distortion (issue #62)."""
        systems = [
            cf.PhaseFieldCrystal2DTriangular(3, 2),
            cf.PhaseFieldCrystal2DSquare(3, 3),
            cf.PhaseFieldCrystal3DBodyCenteredCubic(1, 1, 1),
            cf.PhaseFieldCrystal3DFaceCenteredCubic(1, 1, 1),
            cf.PhaseFieldCrystal3DSimpleCubic(1, 1, 1),
        ]
        for pfc in systems:
            for distort in [False, True]:
                if distort:
                    pfc.conf_apply_distortion(0.1)
                for axis in 'xyz'[:pfc.dim]:
                    with self.subTest(system=type(pfc).__name__, distort=distort, axis=axis):
                        axis_min = getattr(pfc, axis + 'min')
                        axis_max = getattr(pfc, axis + 'max')
                        self.assertAlmostEqual(axis_max - axis_min, getattr(pfc, 'size_' + axis))
                        self.assertAlmostEqual(np.max(getattr(pfc, axis)), axis_max - getattr(pfc, 'd' + axis))

    def test_phase_field_crystal_distortion_updates_midpoints_and_limits(self):
        """The midpoints, rmin/rmax, size_min/size_max and dV follow the grid
        when the crystal is strained."""
        systems = [
            cf.PhaseFieldCrystal1DPeriodic(3),
            cf.PhaseFieldCrystal2DTriangular(3, 2),
            cf.PhaseFieldCrystal2DSquare(3, 3),
            cf.PhaseFieldCrystal3DBodyCenteredCubic(1, 1, 1),
            cf.PhaseFieldCrystal3DFaceCenteredCubic(1, 1, 1),
            cf.PhaseFieldCrystal3DSimpleCubic(1, 1, 1),
        ]
        for pfc in systems:
            for distort in [False, True]:
                if distort:
                    pfc.conf_apply_distortion(0.1)
                with self.subTest(system=type(pfc).__name__, distort=distort):
                    axes = 'xyz'[:pfc.dim]
                    mid = [getattr(pfc, axis).flatten()[getattr(pfc, axis + 'midi')] for axis in axes]
                    np.testing.assert_allclose([getattr(pfc, axis + 'mid') for axis in axes], mid)
                    np.testing.assert_allclose(pfc.rmid, mid[0] if pfc.dim == 1 else mid)
                    np.testing.assert_allclose(pfc.rmin, [pfc.xmin, pfc.ymin, pfc.zmin])
                    np.testing.assert_allclose(pfc.rmax, [pfc.xmax, pfc.ymax, pfc.zmax])
                    sizes = [getattr(pfc, 'size_' + axis) for axis in axes]
                    self.assertAlmostEqual(pfc.size_min, min(sizes))
                    self.assertAlmostEqual(pfc.size_max, max(sizes))
                    self.assertAlmostEqual(pfc.dV*pfc.Res, pfc.volume)

    def test_phase_field_crystal_2d_triangular_dislocation_nodes_strained(self):
        """Dislocations inserted in a strained crystal are found where they were
        inserted (issue #45)."""
        for strain in [0.05, [[0.1, 0], [0, 0.05]]]:
            with self.subTest(strain=strain):
                pfc = cf.PhaseFieldCrystal2DTriangular(30, 18)
                pfc.conf_apply_distortion(strain, update_q_and_a_vectors=True)

                x1, x2, y = pfc.xmax/3, 2*pfc.xmax/3, pfc.ymax/2
                eta = pfc.calc_amplitudes_with_dislocation_dipole(
                    x1=x1, y1=y, x2=x2, y2=y, dislocation_type=1)
                pfc.conf_PFC_from_amplitudes(eta)

                nodes = sorted(pfc.calc_dislocation_nodes(), key=lambda node: node['position'][0])
                self.assertEqual(len(nodes), 2)
                for node, x in zip(nodes, [x1, x2]):
                    self.assertLess(abs(node['position'][0] - x), 2*pfc.dx)
                    self.assertLess(abs(node['position'][1] - y), 2*pfc.dy)

    def test_phase_field_crystal_2d_dislocation_nodes_sheared(self):
        """Dislocations follow the crystal when it is sheared, and so do their
        Burgers vectors (issue #45)."""
        distortions = [
            [[[0, 0.05], [0.05, 0]]],
            [[[0, 0.1], [0, 0]]],
            [[[0.03, 0.1], [-0.05, -0.04]]],
            [[[0, 0.6], [0, 0]]],
            [[[0, 0.1], [0, 0]], [[0, 0], [-0.1, 0]]],  # Two shears
            [[[0, 0.1], [0, 0]], 0.05],  # A shear followed by a uniform stretch
        ]
        for crystal, unit_cells in [(cf.PhaseFieldCrystal2DTriangular, (21, 14)), (cf.PhaseFieldCrystal2DSquare, (21, 21))]:
            pfc0 = crystal(*unit_cells)
            sizes = np.array([pfc0.size_x, pfc0.size_y])
            # One of the dislocations is close to the boundary
            eta = pfc0.calc_amplitudes_with_dislocation_dipole(
                x1=0.27*sizes[0], y1=pfc0.ymid, x2=0.97*sizes[0], y2=pfc0.ymid)
            pfc0.conf_PFC_from_amplitudes(eta)
            pfc0.evolve_PFC(20)
            nodes0 = pfc0.calc_dislocation_nodes()
            self.assertEqual(len(nodes0), 2)

            for steps in distortions:
                with self.subTest(system=crystal.__name__, distortions=steps):
                    pfc = copy.deepcopy(pfc0)
                    F = np.eye(2)
                    for distortion in steps:
                        pfc.conf_apply_distortion(distortion, update_q_and_a_vectors=True)
                        F = (np.eye(2)*(1 + distortion) if isinstance(distortion, float)
                             else np.eye(2) + np.array(distortion)) @ F

                    nodes = pfc.calc_dislocation_nodes()
                    self.assertEqual(len(nodes), 2)
                    for node0 in nodes0:
                        # Compare in the undistorted system, up to a period
                        differences = [np.linalg.solve(F, node['position']) - node0['position'] for node in nodes]
                        distances = [np.linalg.norm(d - sizes*np.round(d/sizes)) for d in differences]
                        nearest = np.argmin(distances)
                        self.assertLess(distances[nearest], 0.25*pfc0.a0)
                        np.testing.assert_allclose(nodes[nearest]['Burgers_vector'], F @ node0['Burgers_vector'], atol=1e-10)

    def test_phase_field_crystal_3d_dislocation_nodes_sheared(self):
        """The nodes stay on the dislocation ring when the crystal is sheared (issue #45)."""
        pfc0 = cf.PhaseFieldCrystal3DBodyCenteredCubic(9, 9, 9)
        radius = pfc0.size_x/4
        pfc0.conf_PFC_from_amplitudes(pfc0.calc_amplitudes_with_dislocation_ring(
            position=pfc0.rmid, radius=radius, normal_vector=[0, 0, 1]))
        pfc0.evolve_PFC(5)
        Burgers_vector = pfc0.calc_dislocation_nodes()[0]['Burgers_vector']

        for distortion in [[[0, 0.05, 0], [0.05, 0, 0], [0, 0, 0]],
                           [[0, 0, 0.15], [0, 0, 0], [0, 0, 0]],
                           [[0.02, 0.1, -0.03], [0, -0.01, 0.07], [0.05, 0, 0.04]]]:
            with self.subTest(distortion=distortion):
                pfc = copy.deepcopy(pfc0)
                pfc.conf_apply_distortion(distortion, update_q_and_a_vectors=True)
                F = np.eye(3) + np.array(distortion)

                nodes = pfc.calc_dislocation_nodes()
                self.assertGreaterEqual(len(nodes), 3)
                for node in nodes:
                    r = np.linalg.solve(F, node['position']) - pfc0.rmid
                    self.assertLess(np.hypot(np.hypot(r[0], r[1]) - radius, r[2]), 0.5*pfc0.a0)

                    sign = np.sign(node['Burgers_vector'] @ F @ Burgers_vector)
                    np.testing.assert_allclose(node['Burgers_vector'], sign*F @ Burgers_vector, atol=1e-10)

                    # The tangent vector follows the ring
                    tangent = F @ [-r[1], r[0], 0]
                    self.assertGreater(abs(node['tangent_vector'] @ tangent)/np.linalg.norm(tangent), 0.95)

    def test_phase_field_crystal_amplitudes_sheared(self):
        """The amplitudes of a perfect crystal are constant also when it is sheared."""
        pfc = cf.PhaseFieldCrystal2DTriangular(6, 4)
        pfc.conf_PFC_from_amplitudes()
        psi = pfc.psi.copy()
        pfc.conf_apply_distortion([[0, 0.1], [0, 0]], update_q_and_a_vectors=True)
        eta = pfc.calc_demodulate_PFC()
        np.testing.assert_allclose(eta, np.mean(eta, axis=(1, 2), keepdims=True)*np.ones(pfc.dims), atol=1e-3)
        self.assertAlmostEqual(np.mean(eta[0]).real, pfc.A, delta=0.01)

        pfc.conf_PFC_from_amplitudes()
        np.testing.assert_allclose(pfc.psi, psi, atol=1e-10)

    def test_phase_field_crystal_dislocation_nodes_sheared_without_q(self):
        """A clear error is raised if the q-vectors did not follow the shear."""
        pfc = cf.PhaseFieldCrystal2DTriangular(3, 2)
        pfc.conf_PFC_from_amplitudes()
        pfc.conf_apply_distortion([[0, 0.1], [0, 0]])
        with self.assertRaisesRegex(Exception, 'update_q_and_a_vectors=True'):
            pfc.calc_dislocation_nodes()

    def test_phase_field_crystal_distortion_transforms_wave_vectors(self):
        """Derivatives are correct, and q and a stay reciprocal to each other,
        also when the distortion is not symmetric."""
        systems = [
            (cf.PhaseFieldCrystal2DTriangular, (2, 1), [[[0, 0.1], [0, 0]], [[0.03, 0.1], [-0.05, -0.04]]]),
            (cf.PhaseFieldCrystal3DBodyCenteredCubic, (1, 1, 1), [
                [[0, 0, 0.15], [0, 0, 0], [0, 0, 0]],
                [[0.02, 0.1, -0.03], [0, -0.01, 0.07], [0.05, 0, 0.04]]]),
        ]
        for crystal, unit_cells, distortions in systems:
            for distortion in distortions:
                with self.subTest(system=crystal.__name__, distortion=distortion):
                    pfc = crystal(*unit_cells)
                    q_dot_a = pfc.q @ pfc.a.T
                    sizes = np.array([pfc.size_x, pfc.size_y, pfc.size_z][:pfc.dim])
                    pfc.conf_apply_distortion(distortion, update_q_and_a_vectors=True)

                    np.testing.assert_allclose(pfc.q @ pfc.a.T, q_dot_a, atol=1e-10)

                    # A plane wave with the periodicity of the distorted system, whose
                    # periods are the columns of F*diag(sizes)
                    periods = (np.eye(pfc.dim) + np.array(distortion)) * sizes
                    k = 2*np.pi*np.array([1, 2, -1][:pfc.dim]) @ np.linalg.inv(periods)
                    r = [pfc.X, pfc.Y] if pfc.dim == 2 else [pfc.X, pfc.Y, pfc.Z]
                    wave = np.exp(1j*sum(k[i]*r[i] for i in range(pfc.dim)))
                    for i in range(pfc.dim):
                        derivative = pfc.ifft(pfc.dif[i]*pfc.fft(wave))
                        np.testing.assert_allclose(derivative, 1j*k[i]*wave, atol=1e-10)

    def test_phase_field_crystal_strain_to_equilibrium_option(self):
        """The crystal is strained to equilibrium by default, but not when
        strain_to_equilibrium is False."""
        systems = [
            (cf.PhaseFieldCrystal2DTriangular, (2, 1)),
            (cf.PhaseFieldCrystal2DSquare, (2, 2)),
            (cf.PhaseFieldCrystal3DBodyCenteredCubic, (1, 1, 1)),
            (cf.PhaseFieldCrystal3DFaceCenteredCubic, (1, 1, 1)),
            (cf.PhaseFieldCrystal3DSimpleCubic, (1, 1, 1)),
        ]
        for crystal, unit_cells in systems:
            with self.subTest(system=crystal.__name__):
                default = crystal(*unit_cells)
                strained = crystal(*unit_cells, strain_to_equilibrium=True)
                unstrained = crystal(*unit_cells, strain_to_equilibrium=False)

                np.testing.assert_allclose(strained.q, default.q)
                self.assertLess(np.linalg.norm(default.q[0]), 1 - 1e-6)

                self.assertAlmostEqual(np.linalg.norm(unstrained.q[0]), 1)
                self.assertAlmostEqual(default.size_x/unstrained.size_x, 1/np.linalg.norm(default.q[0]))
                self.assertEqual(unstrained.A, unstrained.A_proto)
                self.assertEqual(unstrained.el_lambda, unstrained.el_lambda_proto)
                self.assertEqual(unstrained.el_mu, unstrained.el_mu_proto)
                self.assertEqual(unstrained.el_gamma, unstrained.el_gamma_proto)

                unstrained.conf_PFC_from_amplitudes()
                unstrained.evolve_PFC(5, suppress_output=True)
                self.assertTrue(np.all(np.isfinite(unstrained.psi)))

    def test_phase_field_crystal_unconserved_init(self):
        """Crystals with unconserved dynamics can be created, and start with the
        mean density at which the chemical potential vanishes."""
        systems = [
            (cf.PhaseFieldCrystal2DTriangular, (1, 1)),
            (cf.PhaseFieldCrystal2DSquare, (1, 1)),
            (cf.PhaseFieldCrystal3DBodyCenteredCubic, (1, 1, 1)),
            (cf.PhaseFieldCrystal3DFaceCenteredCubic, (1, 1, 1)),
            (cf.PhaseFieldCrystal3DSimpleCubic, (1, 1, 1)),
        ]
        for crystal, unit_cells in systems:
            with self.subTest(system=crystal.__name__):
                pfc = crystal(*unit_cells, type_of_evolution='unconserved')
                self.assertEqual(pfc.type_of_evolution, 'unconserved')

                pfc.conf_PFC_from_amplitudes()
                pfc.evolve_PFC(200, suppress_output=True)
                self.assertLess(abs(np.mean(pfc.psi[0]) - pfc.psi0), 0.01)
                _, chemical_potential = pfc.calc_PFC_free_energy_density_and_chemical_potential()
                self.assertLess(np.max(np.abs(chemical_potential)), 1e-2)

    ## Stress and chemical potential tests
    # The unstrained crystals (|q| = 1) with proto amplitudes are used, so that the
    # expressions in Skogvoll et al., Phys. Rev. B 103, 224107 (2021) apply exactly.

    def get_unstrained_crystals(self):
        systems = [
            cf.PhaseFieldCrystal2DTriangular(1, 1, for_properties_calculation=True),
            cf.PhaseFieldCrystal2DSquare(1, 1, for_properties_calculation=True),
            cf.PhaseFieldCrystal3DBodyCenteredCubic(1, 1, 1, for_properties_calculation=True),
            cf.PhaseFieldCrystal3DFaceCenteredCubic(1, 1, 1, for_properties_calculation=True),
            cf.PhaseFieldCrystal3DSimpleCubic(1, 1, 1, for_properties_calculation=True),
        ]
        for pfc in systems:
            pfc.conf_PFC_from_amplitudes()
        return systems

    def get_strained_copy(self, pfc, distortion):
        pfc_strained = copy.deepcopy(pfc)
        pfc_strained.conf_apply_distortion(distortion.tolist())
        return pfc_strained

    def get_mean_stress(self, pfc):
        """The spatial average of h_ij as a symmetric matrix."""
        stress = pfc.calc_stress_tensor_microscopic()
        h = np.zeros((pfc.dim, pfc.dim))
        for component, (i, j) in zip(stress, zip(*np.triu_indices(pfc.dim))):
            h[i, j] = h[j, i] = np.mean(component)
        return h

    def get_base_distortion(self, dim):
        return np.array([[0.03, 0.02, 0.01], [0.02, -0.01, 0.015], [0.01, 0.015, 0.02]])[:dim, :dim]

    def test_phase_field_crystal_chemical_potential_is_functional_derivative(self):
        """The chemical potential gives the change in free energy when psi changes."""
        epsilon = 1e-4
        for pfc in self.get_unstrained_crystals():
            with self.subTest(system=type(pfc).__name__):
                psi = pfc.psi[0]
                variation = 0.1 + psi**2
                f = [np.mean(pfc.calc_PFC_free_energy_density_and_chemical_potential(field, pfc.fft(field))[0])
                     for field in [psi + epsilon*variation, psi - epsilon*variation]]
                _, chemical_potential = pfc.calc_PFC_free_energy_density_and_chemical_potential()
                np.testing.assert_allclose(np.mean(chemical_potential*variation), (f[0] - f[1])/(2*epsilon), rtol=1e-5)

    def test_phase_field_crystal_stress_at_constant_density(self):
        """h_ij is the change in free energy density under strain at constant
        macroscopic density (eq. 20), also after coarse-graining."""
        epsilon = 1e-4
        for pfc in self.get_unstrained_crystals():
            pfc = self.get_strained_copy(pfc, self.get_base_distortion(pfc.dim))
            h = self.get_mean_stress(pfc)
            coarse_grained = pfc.calc_stress_tensor()
            for n, (i, j) in enumerate(zip(*np.triu_indices(pfc.dim))):
                with self.subTest(system=type(pfc).__name__, i=i, j=j):
                    strain = np.zeros((pfc.dim, pfc.dim))
                    strain[i, j] = strain[j, i] = epsilon
                    f = []
                    for sign in [1, -1]:
                        strained = self.get_strained_copy(pfc, sign*strain)
                        f.append(strained.calc_free_energy()/strained.volume)
                    # An off-diagonal strain enters twice, as e_ij and e_ji
                    expected = (f[0] - f[1])/(2*epsilon)/(1 if i == j else 2)
                    np.testing.assert_allclose(h[i, j], expected, atol=1e-5*np.max(np.abs(h)))
                    np.testing.assert_allclose(np.mean(coarse_grained[n]), h[i, j], atol=1e-10)

    def test_phase_field_crystal_stress_conserving_mass(self):
        """(f - mu*psi)*delta_ij + h_ij is the change in free energy when the
        density changes with the volume (eqs. 9 and 19)."""
        epsilon = 1e-4
        for pfc in self.get_unstrained_crystals():
            pfc = self.get_strained_copy(pfc, self.get_base_distortion(pfc.dim))
            psi = pfc.psi[0]
            f, chemical_potential = pfc.calc_PFC_free_energy_density_and_chemical_potential()
            sigma = np.mean(f - chemical_potential*psi)*np.eye(pfc.dim) + self.get_mean_stress(pfc)
            for i in range(pfc.dim):
                with self.subTest(system=type(pfc).__name__, i=i):
                    F = []
                    for sign in [1, -1]:
                        strain = np.zeros((pfc.dim, pfc.dim))
                        strain[i, i] = sign*epsilon
                        strained = self.get_strained_copy(pfc, strain)
                        strained.psi[0] = psi/(1 + sign*epsilon)
                        strained.psi_f = strained.fft(strained.psi)
                        F.append(strained.calc_free_energy()/pfc.volume)
                    np.testing.assert_allclose(sigma[i, i], (F[0] - F[1])/(2*epsilon), rtol=1e-5)

    def test_phase_field_crystal_elastic_constants_from_stress(self):
        """The expressions for the elastic constants match the linear response of h_ij."""
        epsilon = 1e-5
        for pfc in self.get_unstrained_crystals():
            with self.subTest(system=type(pfc).__name__):
                def response(i, j):
                    strain = np.zeros((pfc.dim, pfc.dim))
                    strain[i, j] = strain[j, i] = epsilon
                    return (self.get_mean_stress(self.get_strained_copy(pfc, strain))
                            - self.get_mean_stress(self.get_strained_copy(pfc, -strain)))/(2*epsilon)
                h = response(0, 0)
                el_lambda = h[1, 1]
                el_mu = response(0, 1)[0, 1]/2
                el_gamma = h[0, 0] - el_lambda - 2*el_mu
                tolerance = 1e-5*el_mu
                self.assertLess(abs(el_lambda - pfc.el_lambda_proto), tolerance)
                self.assertLess(abs(el_mu - pfc.el_mu_proto), tolerance)
                self.assertLess(abs(el_gamma - pfc.el_gamma_proto), tolerance)

    ## 2D square tests

    def test_phase_field_crystal_2d_square_initial_amplitudes(self):

        params = [
            {'nx': 1, 'ny': 1, 'r': -0.1, 't': 0, 'v': 1, 'psi0': -0.1},
            {'nx': 1, 'ny': 1, 'r': -0.2, 't': 0, 'v': 1, 'psi0': -0.2},
            {'nx': 1, 'ny': 1, 'r': -0.3, 't': 0, 'v': 1, 'psi0': -0.3},
            # Add more parameter combinations as needed
        ]

        #The following values were calculated using the legacy PFC matlab code from Vidars PhD
        As = [0.098138558341561,
              0.132946527647919,
              0.152161548344077]

        Bs = [0.046917143364986,
              0.073844303366386,
              0.090505473985471]

        for p, A, B in zip(params, As, Bs):
            with self.subTest(p=p):
                try:
                    pfc = cf.PhaseFieldCrystal2DSquare(**p)
                    pfc.conf_PFC_from_amplitudes()
                    self.assertAlmostEqual(pfc.A_proto, A, places=5)
                    self.assertAlmostEqual(pfc.B_proto, B, places=5)
                except Exception as e:
                    self.fail(f"PFC Square amplitude calculation failed with {p}: {e}")

    def test_phase_field_crystal_2d_square_identify_dislocations(self):
        
        # Positions of the dislocations

        for dislocation_type in [1,2]:
            try:
                # Initialize PFC
                pfc = cf.PhaseFieldCrystal2DSquare(21, 21)
                x1=pfc.xmax/3 
                y1=pfc.ymax/2
                x2=2*pfc.xmax/3
                y2=pfc.ymax/2

                eta = pfc.calc_amplitudes_with_dislocation_dipole(
                    dislocation_type=1,
                    x1=x1, y1=y1,
                    x2=x2, y2=y2)
                pfc.conf_PFC_from_amplitudes(eta)
                pfc.evolve_PFC(100)
                dislocation_nodes = pfc.calc_dislocation_nodes()

                # Check if there are two dislocations
                self.assertEqual(len(dislocation_nodes),2)
                
                # Check if the dislocations are correct
                for dislocation in dislocation_nodes:
                    self.assertEqual(np.linalg.norm(dislocation['Burgers_vector']), pfc.a0)
                    if (dislocation['Burgers_vector'] == -pfc.a[dislocation_type-1]).all():
                        self.assertAlmostEqual(dislocation['position'][0],x1,delta=pfc.a0)
                        self.assertAlmostEqual(dislocation['position'][1],y1,delta=pfc.a0)

                    elif (dislocation['Burgers_vector'] == pfc.a[dislocation_type-1]).all():
                        self.assertAlmostEqual(dislocation['position'][0],x2,delta=pfc.a0)
                        self.assertAlmostEqual(dislocation['position'][1],y2,delta=pfc.a0)

            except Exception as e:
                self.fail(f"PFC Square dislocation identification failed with dislocation type {dislocation_type}: {e}")


    def test_phase_field_crystal_3d_body_centered_cubic_initial_amplitudes(self):

        params = [
            {'nx': 1, 'ny': 1, 'nz': 1, 'r': -0.1, 't': 0, 'v': 1, 'psi0': -0.125},
            {'nx': 1, 'ny': 1, 'nz': 1, 'r': -0.2, 't': 0, 'v': 1, 'psi0': -0.225},
            {'nx': 1, 'ny': 1, 'nz': 1, 'r': -0.3, 't': 0, 'v': 1, 'psi0': -0.325},
            # Add more parameter combinations as needed
        ]

        # The following values were calculated using the legacy PFC matlab code from Vidars PhD
        As = [0.054854797457965,
              0.074378423185648,
              0.082099011165377]

        for p, A in zip(params, As):
            with self.subTest(p=p):
                try:
                    pfc = cf.PhaseFieldCrystal3DBodyCenteredCubic(**p)
                    pfc.conf_PFC_from_amplitudes()
                    self.assertAlmostEqual(pfc.A_proto, A, places=5)
                except Exception as e:
                    self.fail(f"PFC BCC amplitude calculation failed with {p}: {e}")


    def test_phase_field_crystal_3d_face_centered_cubic_initial_amplitudes(self):

        params = [
            {'nx': 1, 'ny': 1, 'nz': 1, 'r': -0.1, 't': 0, 'v': 1, 'psi0': -0.125},
            {'nx': 1, 'ny': 1, 'nz': 1, 'r': -0.2, 't': 0, 'v': 1, 'psi0': -0.225},
            {'nx': 1, 'ny': 1, 'nz': 1, 'r': -0.3, 't': 0, 'v': 1, 'psi0': -0.325},
            # Add more parameter combinations as needed
        ]

        # The following values were calculated using the legacy PFC matlab code from Vidars PhD
        As = [0.056481938628754,
              0.077467125827116,
              0.088828545091084]

        Bs = [0.038972621699196,
              0.056347683829042,
              0.066589290566421]

        for p, A, B in zip(params, As, Bs):
            with self.subTest(p=p):
                try:
                    pfc = cf.PhaseFieldCrystal3DFaceCenteredCubic(**p)
                    pfc.conf_PFC_from_amplitudes()
                    self.assertAlmostEqual(pfc.A_proto, A, places=5)
                    self.assertAlmostEqual(pfc.B_proto, B, places=5)
                except Exception as e:
                    self.fail(f"PFC FCC amplitude calculation failed with {p}: {e}")

    def test_phase_field_crystal_3d_body_centered_cubic_identify_dislocations(self):
        # Set the plane equation
        a = 0.3
        b = 0.7
        c = 0.1
        
        for dislocation_type in range(1,5):
            try:
                pfc = cf.PhaseFieldCrystal3DBodyCenteredCubic(nx=13, ny=13, nz=13)
                # Insert a dislocation ring
                eta = pfc.calc_amplitudes_with_dislocation_ring(
                    normal_vector=[a,b,c],
                    position=pfc.rmid,
                    radius=pfc.xmax/3,
                    dislocation_type=dislocation_type
                )
                pfc.conf_PFC_from_amplitudes(eta)

                # Relax the system
                pfc.evolve_PFC(20)
                dislocation_nodes = pfc.calc_dislocation_nodes()
                
                #Check that there are nodes
                self.assertGreater(len(dislocation_nodes),0,"Dislocation nodes not found")

                #Check that all the nodes belong to the correct plane
                for dislocation_node in dislocation_nodes:
                    # Calculate the plane equation
                    plane_equation = a*(dislocation_node['position'][0]-pfc.rmid[0]) \
                                    + b*(dislocation_node['position'][1]-pfc.rmid[1]) \
                                    + c*(dislocation_node['position'][2]-pfc.rmid[2])

                    # Check if the plane equation is zero
                    self.assertAlmostEqual(plane_equation,0,delta=0.5*pfc.a0)
                    
                    # Check that the Burgers vector is correct
                    print(dislocation_node['Burgers_vector'])
                    print(pfc.a[dislocation_type-1])
                    self.assertTrue((dislocation_node['Burgers_vector'] == pfc.a[dislocation_type-1]).all())

            except Exception as e:
                self.fail(f"PFC BCC dislocation identification failed with dislocation type {dislocation_type}: {e}")
    
    def test_phase_field_crystal_3d_face_centered_cubic_identify_dislocations(self):
        # Set the plane equation
        a = 0.1
        b = 0.5
        c = 0.3
        
        for dislocation_type in range(1,7):
            try:
                pfc = cf.PhaseFieldCrystal3DFaceCenteredCubic(nx=13, ny=13, nz=13)
                # Insert a dislocation ring
                eta = pfc.calc_amplitudes_with_dislocation_ring(
                    normal_vector=[a,b,c],
                    position=pfc.rmid,
                    radius=pfc.xmax/3,
                    dislocation_type=dislocation_type
                )
                pfc.conf_PFC_from_amplitudes(eta)

                # Relax the system
                pfc.evolve_PFC(20)
                dislocation_nodes = pfc.calc_dislocation_nodes()
                
                #Check that there are nodes
                self.assertGreater(len(dislocation_nodes),0,"Dislocation nodes not found")

                #Check that all the nodes belong to the correct plane
                for dislocation_node in dislocation_nodes:
                    # Calculate the plane equation
                    plane_equation = a*(dislocation_node['position'][0]-pfc.rmid[0]) \
                                    + b*(dislocation_node['position'][1]-pfc.rmid[1]) \
                                    + c*(dislocation_node['position'][2]-pfc.rmid[2])

                    # Check if the plane equation is zero
                    self.assertAlmostEqual(plane_equation,0,delta=0.5*pfc.a0)
                    
                    # Check that the Burgers vector is correct
                    self.assertTrue((dislocation_node['Burgers_vector'] == pfc.a[dislocation_type-1]).all())

            except Exception as e:
                self.fail(f"PFC FCC dislocation identification failed with dislocation type {dislocation_type}: {e}")

    def test_phase_field_crystal_3d_simple_cubic_initial_amplitudes(self):

        params = [
            {'nx': 1, 'ny': 1, 'nz': 1, 'r': -0.1, 't': 0, 'v': 1, 'psi0': -0.125},
            {'nx': 1, 'ny': 1, 'nz': 1, 'r': -0.2, 't': 0, 'v': 1, 'psi0': -0.225},
            {'nx': 1, 'ny': 1, 'nz': 1, 'r': -0.3, 't': 0, 'v': 1, 'psi0': -0.325},
            # Add more parameter combinations as needed
        ]

        # The following values were calculated using the legacy PFC matlab code from Vidars PhD
        As = [0.072799451159192,
              0.082792401061476,
              0.090170308517259]

        Bs = [0.020831100850532,
              0.037148906733000,
              0.047858014941568]

        Cs = [-0.004840409953021,
              0.011422779247214,
              0.022268287314380]

        for p, A, B, C in zip(params, As, Bs, Cs):
            with self.subTest(p=p):
                try:
                    pfc = cf.PhaseFieldCrystal3DSimpleCubic(**p)
                    pfc.conf_PFC_from_amplitudes()
                    self.assertAlmostEqual(pfc.A_proto, A, places=5)
                    self.assertAlmostEqual(pfc.B_proto, B, places=5)
                    self.assertAlmostEqual(pfc.C_proto, C, places=5)
                except Exception as e:
                    self.fail(f"PFC Simple Cubic amplitude calculation failed with {p}: {e}")

    def test_phase_field_crystal_3d_simple_cubic_identify_dislocations(self):
        # Set the plane equation
        a = 0.8
        b = 0.3
        c = 0.1
        
        for dislocation_type in range(1,4):
            try:
                pfc = cf.PhaseFieldCrystal3DSimpleCubic(nx=17, ny=17, nz=17)
                # Insert a dislocation ring
                eta = pfc.calc_amplitudes_with_dislocation_ring(
                    normal_vector=[a,b,c],
                    position=pfc.rmid,
                    radius=pfc.xmax/3,
                    dislocation_type=dislocation_type
                )
                pfc.conf_PFC_from_amplitudes(eta)

                # Relax the system
                pfc.evolve_PFC(20)
                dislocation_nodes = pfc.calc_dislocation_nodes()
                
                #Check that there are nodes
                self.assertGreater(len(dislocation_nodes),0,"Dislocation nodes not found")

                #Check that all the nodes belong to the correct plane
                for dislocation_node in dislocation_nodes:
                    # Calculate the plane equation
                    plane_equation = a*(dislocation_node['position'][0]-pfc.rmid[0]) \
                                    + b*(dislocation_node['position'][1]-pfc.rmid[1]) \
                                    + c*(dislocation_node['position'][2]-pfc.rmid[2])

                    # Check if the plane equation is zero
                    self.assertAlmostEqual(plane_equation,0,delta=0.5*pfc.a0)
                    
                    # Check that the Burgers vector is correct
                    self.assertTrue((dislocation_node['Burgers_vector'] == pfc.a[dislocation_type-1]).all())

            except Exception as e:
                self.fail(f"PFC FCC dislocation identification failed with dislocation type {dislocation_type}: {e}")

    def test_conf_create_polycrystal_circular(self):
        """The inclusion must be rotated inside a disk in 2D and a cylinder along the z-axis in 3D"""
        for pfc in [cf.PhaseFieldCrystal2DTriangular(8, 5), cf.PhaseFieldCrystal3DBodyCenteredCubic(4, 4, 2)]:
            with self.subTest(dim=pfc.dim):
                position = [0.6*pfc.xmax, 0.4*pfc.ymax] + ([0] if pfc.dim == 3 else [])
                radius = 0.25*pfc.size_x
                pfc.conf_create_polycrystal('circular', rotation=0.3, position=position, radius=radius,
                                            relaxation_time=0)

                inside = (pfc.x - position[0])**2 + (pfc.y - position[1])**2 <= radius**2
                if pfc.dim == 3:
                    inside = inside*np.ones((1, 1, pfc.zRes), dtype=bool)
                expected = np.where(inside, pfc.calc_PFC_from_amplitudes(rotation=[0, 0, 0.3]),
                                    pfc.calc_PFC_from_amplitudes())
                np.testing.assert_allclose(pfc.psi[0], expected, atol=1e-12)

    def test_conf_create_polycrystal_evolves(self):
        for pfc in [cf.PhaseFieldCrystal2DTriangular(8, 5), cf.PhaseFieldCrystal3DBodyCenteredCubic(3, 3, 3)]:
            for type in ['circular', 'four_grain']:
                with self.subTest(dim=pfc.dim, type=type):
                    pfc.conf_create_polycrystal(type, relaxation_time=1)
                    self.assertTrue(np.all(np.isfinite(pfc.psi)))

    def test_conf_create_polycrystal_1D(self):
        pfc = cf.PhaseFieldCrystal1DPeriodic(8)
        for type in ['circular', 'four_grain']:
            with self.assertRaisesRegex(Exception, 'not valid for 1 dimension'):
                pfc.conf_create_polycrystal(type)


if __name__ == '__main__':
    unittest.main()
    
