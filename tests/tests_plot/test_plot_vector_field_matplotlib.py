import unittest
import sys
import os
import numpy as np
import matplotlib

# Run
# Adjust the path to import the comfit package 
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '../../')))
import comfit as cf

class TestPlotVectorFieldMatplotlib(unittest.TestCase):

    def setUp(self):
        """Initialize the BaseSystem object for testing."""
        self.system1D = cf.BaseSystem(1, xRes=20)
        self.system2D = cf.BaseSystem(2, xRes=20, yRes=20)
        self.system3D = cf.BaseSystem(3, xRes=10, yRes=10, zRes=10)

        self.system1D.plot_lib = 'matplotlib'
        self.system2D.plot_lib = 'matplotlib'
        self.system3D.plot_lib = 'matplotlib'

    def tearDown(self):
        """Close all figures after each test."""
        import matplotlib.pyplot as plt
        plt.close('all')

    def test_plot_1D_vector_dim1(self):
        """Test 1D vector field with vector dimension 1."""
        vector_field = (np.random.rand(self.system1D.xRes),)
        fig, ax = self.system1D.plot_vector_field(vector_field)
        self.assertIsInstance(fig, matplotlib.figure.Figure)
        self.assertIsInstance(ax, matplotlib.axes.Axes)

    def test_plot_1D_vector_dim2(self):
        """Test 1D vector field with vector dimension 2."""
        vector_field = (np.random.rand(self.system1D.xRes), np.random.rand(self.system1D.xRes))
        fig, ax = self.system1D.plot_vector_field(vector_field)
        self.assertIsInstance(fig, matplotlib.figure.Figure)
        self.assertIsInstance(ax, matplotlib.axes.Axes)

    def test_plot_1D_vector_dim3(self):
        """Test 1D vector field with vector dimension 3."""
        vector_field = (
            np.random.rand(self.system1D.xRes),
            np.random.rand(self.system1D.xRes),
            np.random.rand(self.system1D.xRes)
        )
        fig, ax = self.system1D.plot_vector_field(vector_field)
        self.assertIsInstance(fig, matplotlib.figure.Figure)
        self.assertIsInstance(ax, matplotlib.axes.Axes)

    def test_plot_1D_vector_dim3_arrows(self):
        """The arrows fit in the plot, also in large systems."""
        for xRes in [21, 101, 401]:
            for vector in [[1, 0, 0], [0, 2, 0], [0, 0, 1], [1, 1, 1]]:
                with self.subTest(xRes=xRes, vector=vector):
                    bs = cf.BaseSystem(1, xRes=xRes, plot_lib='matplotlib')
                    bs.a0 = 2
                    field = np.array(vector)[:, None]*np.ones(xRes)
                    field[:, 0] = np.nan
                    field[:, -1] = 0
                    fig, ax = bs.plot_vector_field(field)

                    # The shafts come first, and then the two sides of the heads
                    segments = np.array(ax.collections[0]._segments3d)
                    self.assertTrue(np.all(np.isfinite(segments)))
                    shafts = segments[:len(segments)//3]
                    vectors = shafts[:, 0] - shafts[:, 1]
                    expected = np.array(vector)/np.linalg.norm(vector)*[xRes/15/2, 1, 1]
                    np.testing.assert_allclose(vectors, np.tile(expected, (len(shafts), 1)), atol=1e-9)

                    # The heads are small in all directions
                    heads = segments[len(shafts):]
                    self.assertLess(np.max(np.abs(heads[:, 0] - heads[:, 1])/[xRes/2, 2, 2]), 0.16)
                    # and equally wide for all directions
                    width = (heads[:len(shafts), 1] - heads[len(shafts):, 1])/[xRes/2, 2, 2]
                    np.testing.assert_allclose(np.linalg.norm(width, axis=1), 0.07)

        # Fields without any arrows
        for value in [0, np.nan]:
            bs.plot_vector_field(value*np.ones([3, xRes]))

    def test_plot_2D_vector_dim1(self):
        """Test 2D vector field with vector dimension 1."""
        vector_field = (np.random.rand(self.system2D.xRes, self.system2D.yRes),)
        fig, ax = self.system2D.plot_vector_field(vector_field)
        self.assertIsInstance(fig, matplotlib.figure.Figure)
        self.assertIsInstance(ax, matplotlib.axes.Axes)

    def test_plot_2D_vector_dim2(self):
        """Test 2D vector field with vector dimension 2."""
        vector_field = (
            np.random.rand(self.system2D.xRes, self.system2D.yRes),
            np.random.rand(self.system2D.xRes, self.system2D.yRes)
        )
        fig, ax = self.system2D.plot_vector_field(vector_field)
        self.assertIsInstance(fig, matplotlib.figure.Figure)
        self.assertIsInstance(ax, matplotlib.axes.Axes)

    def test_plot_2D_vector_dim3(self):
        """Test 2D vector field with vector dimension 3."""
        vector_field = (
            np.random.rand(self.system2D.xRes, self.system2D.yRes),
            np.random.rand(self.system2D.xRes, self.system2D.yRes),
            np.random.rand(self.system2D.xRes, self.system2D.yRes)
        )
        fig, ax = self.system2D.plot_vector_field(vector_field)
        self.assertIsInstance(fig, matplotlib.figure.Figure)
        self.assertIsInstance(ax, matplotlib.axes.Axes)

    def test_plot_2D_vector_dim3_arrows(self):
        """The arrows have a suitable length and the right direction, also in systems that are not square."""
        for xRes, yRes, amplitude in [(21, 21, 1), (101, 101, 50), (61, 21, 0.1)]:
            with self.subTest(xRes=xRes, yRes=yRes):
                bs = cf.BaseSystem(2, xRes=xRes, yRes=yRes, plot_lib='matplotlib')
                bs.a0 = 2
                angle = bs.x/8 + 0*bs.y
                field = amplitude*np.array([np.cos(angle), np.sin(angle)*0.6, np.sin(angle)*0.8])
                field[:, 0, 0] = np.nan
                spacing = max(xRes//20, 1)
                fig, ax = bs.plot_vector_field(field)

                # The first segments are the shafts
                segments = np.array(ax.collections[0]._segments3d)
                shafts = segments[:len(segments)//3]
                vectors = np.abs(shafts[:, 0] - shafts[:, 1])
                expected = np.abs(field[:, ::spacing, ::spacing].reshape(3, -1).T)/amplitude*1.5*spacing/2
                expected = expected[~np.isnan(expected[:, 0])]
                vectors = vectors[~np.isnan(vectors[:, 0])]
                np.testing.assert_allclose(vectors, expected, atol=1e-9)

                # The same length is as long along each axis
                widths = [np.ptp(ax.get_xlim3d()), np.ptp(ax.get_ylim3d()), np.ptp(ax.get_zlim3d())]
                np.testing.assert_allclose(ax._box_aspect/widths, (ax._box_aspect/widths)[0])

        # Limits given by the user are kept
        fig, ax = bs.plot_vector_field(field, zlim=[-2, 3])
        np.testing.assert_allclose(ax.get_zlim3d(), [-2, 3])
        fig, ax = bs.plot_vector_field(field, zmax=3)
        np.testing.assert_allclose(ax.get_zlim3d(), [-5, 3])

        # Fields without any arrows
        for value in [0, np.nan]:
            bs.plot_vector_field(value*field)

    def test_plot_3D_vector_dim1(self):
        """Test 3D vector field with vector dimension 1."""
        vector_field = (np.random.rand(self.system3D.xRes, self.system3D.yRes, self.system3D.zRes),)
        fig, ax = self.system3D.plot_vector_field(vector_field)
        self.assertIsInstance(fig, matplotlib.figure.Figure)
        self.assertIsInstance(ax, matplotlib.axes.Axes)

    def test_plot_3D_vector_dim2(self):
        """Test 3D vector field with vector dimension 2."""
        vector_field = (
            np.random.rand(self.system3D.xRes, self.system3D.yRes, self.system3D.zRes),
            np.random.rand(self.system3D.xRes, self.system3D.yRes, self.system3D.zRes)
        )
        fig, ax = self.system3D.plot_vector_field(vector_field)
        self.assertIsInstance(fig, matplotlib.figure.Figure)
        self.assertIsInstance(ax, matplotlib.axes.Axes)

    def test_plot_3D_vector_dim3(self):
        """Test 3D vector field with vector dimension 3."""
        vector_field = (
            np.random.rand(self.system3D.xRes, self.system3D.yRes, self.system3D.zRes),
            np.random.rand(self.system3D.xRes, self.system3D.yRes, self.system3D.zRes),
            np.random.rand(self.system3D.xRes, self.system3D.yRes, self.system3D.zRes)
        )
        fig, ax = self.system3D.plot_vector_field(vector_field)
        self.assertIsInstance(fig, matplotlib.figure.Figure)
        self.assertIsInstance(ax, matplotlib.axes.Axes)

if __name__ == '__main__':
    unittest.main()
