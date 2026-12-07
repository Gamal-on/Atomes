"""Tests for Step 1 — dev1 Becke / Lebedev / Gauss–Chebyshev grid & weights."""

from __future__ import annotations

import math
import unittest

import numpy as np

from Calculs.poids import becke_weights, compute_grid_weights
from Grid.becke_grid import generate_grid


class TestBeckeGrid(unittest.TestCase):
    def test_generate_grid_shape_and_sphere_symmetry(self) -> None:
        atom_dict = {
            1: {"element": "C", "Z": 6.0, "center": np.array([0.0, 0.0, 0.0])}
        }
        cart_array, grid = generate_grid(atom_dict, n_radial=5, lebedev_order=29)
        self.assertIn(1, cart_array)
        # lebedev_29 has 302 angular points -> 5 * 302 = 1510 points
        self.assertEqual(cart_array[1].shape, (5 * 302, 3))
        self.assertEqual(grid.shape, (5 * 302, 3))
        # Spherical symmetry around origin implies zero mean coordinates
        self.assertTrue(np.allclose(grid.mean(axis=0), 0.0, atol=1e-12))

    def test_becke_weights_partition_of_unity(self) -> None:
        centers = np.array([[0.0, 0.0, 0.0], [2.2, 0.0, 0.0]])
        pts = np.array([[0.1, 0.2, 0.3], [1.1, 0.0, 0.0], [2.1, -0.4, 0.5]])
        w = becke_weights(pts, centers, Z=[6, 8], k=3, adjust=True)
        self.assertEqual(w.shape, (2, 3))
        np.testing.assert_allclose(w.sum(axis=0), 1.0, atol=1e-14)
        self.assertTrue(np.all((w >= 0.0) & (w <= 1.0)))

    def test_lebedev_unit_sphere_quadrature_exactness(self) -> None:
        # Integrating Gaussian exp(-r^2) over R^3 equals pi^(3/2)
        atom_dict = {
            1: {"element": "C", "Z": 6.0, "center": np.array([0.0, 0.0, 0.0])}
        }
        _, grid = generate_grid(atom_dict, n_radial=50, lebedev_order=29)
        w = compute_grid_weights(atom_dict, grid, n_radial=50, lebedev_order=29)
        r2 = np.sum(grid**2, axis=1)
        val = float(np.sum(np.exp(-r2) * w))
        self.assertAlmostEqual(val, math.pi**1.5, places=8)

    def test_slater_orbitals_two_center_becke(self) -> None:
        # Classic two-center Slater 1s norm, 2px norm, and overlap integral S_AB
        # with dev1 Bragg-Slater element radii & Becke adjustment
        d = 1.0
        coord_a = np.array([0.0, 0.0, 0.0])
        coord_b = np.array([d, 0.0, 0.0])
        atom_dict = {
            1: {"element": "H", "Z": 1.0, "center": coord_a},
            2: {"element": "H", "Z": 1.0, "center": coord_b},
        }
        _, grid = generate_grid(atom_dict, n_radial=50, lebedev_order=53)
        w = compute_grid_weights(
            atom_dict, grid, n_radial=50, lebedev_order=53, adjust=True
        )
        x, y, z = grid[:, 0], grid[:, 1], grid[:, 2]

        r_a = np.sqrt(
            (x - coord_a[0]) ** 2 + (y - coord_a[1]) ** 2 + (z - coord_a[2]) ** 2
        )
        r_b = np.sqrt(
            (x - coord_b[0]) ** 2 + (y - coord_b[1]) ** 2 + (z - coord_b[2]) ** 2
        )
        psi_1s_a = (1.0 / math.sqrt(math.pi)) * np.exp(-r_a)
        psi_1s_b = (1.0 / math.sqrt(math.pi)) * np.exp(-r_b)
        psi_2px_a = (x - coord_a[0]) * np.exp(-r_a)

        norm_1s = float(np.sum((psi_1s_a**2) * w))
        norm_2px = float(np.sum((psi_2px_a**2) * w))
        s_ab = float(np.sum((psi_1s_a * psi_1s_b) * w))
        s_ab_exact = math.exp(-d) * (1.0 + d + (d**2) / 3.0)

        self.assertLess(abs(norm_1s - 1.0), 1e-7)
        self.assertLess(abs(norm_2px - math.pi), 1e-7)
        self.assertLess(abs(s_ab - s_ab_exact), 1e-7)


if __name__ == "__main__":
    unittest.main()
