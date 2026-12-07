"""Tests for Step 1 — Becke / Lebedev / Gauss–Chebyshev integration grid."""

from __future__ import annotations

import math
import unittest

import numpy as np

from Grid.becke_grid import generate_grid
from Grid.calcul import integrer_fonction, preparer_grille_et_poids


class TestBeckeGrid(unittest.TestCase):
    def test_generate_grid_shape_and_sphere_symmetry(self) -> None:
        centers = [np.array([0.0, 0.0, 0.0])]
        grid = generate_grid(radial_lenght=5, centers_coordinates=centers, ordre_choisi=29, r_m=1.0, units="angstrom")
        self.assertIsNotNone(grid)
        # lebedev_29 has 302 angular points -> 5 * 302 = 1510 points
        self.assertEqual(grid.shape, (1, 5 * 302, 3))
        # Spherical symmetry around origin implies zero mean coordinates
        self.assertTrue(np.allclose(grid[0].mean(axis=0), 0.0, atol=1e-12))

    def test_lebedev_unit_sphere_quadrature_exactness(self) -> None:
        # Integrating Gaussian exp(-r^2) over R^3 equals pi^(3/2)
        coords = [np.array([0.0, 0.0, 0.0])]
        x, y, z, w = preparer_grille_et_poids(coords, P=40, ordre_choisi=29, r_m=1.0)
        val = integrer_fonction(lambda a, b, c: np.exp(-(a**2 + b**2 + c**2)), x, y, z, w)
        exact = math.pi**1.5
        self.assertAlmostEqual(val, exact, places=8)

    def test_slater_orbitals_two_center_becke(self) -> None:
        # Classic two-center Slater 1s norm, 2px norm, and overlap integral S_AB
        d = 1.0
        coord_a = np.array([0.0, 0.0, 0.0])
        coord_b = np.array([d, 0.0, 0.0])
        x, y, z, w = preparer_grille_et_poids([coord_a, coord_b], P=50, ordre_choisi=53, r_m=0.5)

        r_a = np.sqrt((x - coord_a[0]) ** 2 + (y - coord_a[1]) ** 2 + (z - coord_a[2]) ** 2)
        r_b = np.sqrt((x - coord_b[0]) ** 2 + (y - coord_b[1]) ** 2 + (z - coord_b[2]) ** 2)
        psi_1s_a = (1.0 / math.sqrt(math.pi)) * np.exp(-r_a)
        psi_1s_b = (1.0 / math.sqrt(math.pi)) * np.exp(-r_b)
        psi_2px_a = (x - coord_a[0]) * np.exp(-r_a)

        norm_1s = float(np.sum((psi_1s_a**2) * w))
        norm_2px = float(np.sum((psi_2px_a**2) * w))
        s_ab = float(np.sum((psi_1s_a * psi_1s_b) * w))
        s_ab_exact = math.exp(-d) * (1.0 + d + (d**2) / 3.0)

        self.assertLess(abs(norm_1s - 1.0), 1e-8)
        self.assertLess(abs(norm_2px - math.pi), 1e-8)
        self.assertLess(abs(s_ab - s_ab_exact), 1e-8)


if __name__ == "__main__":
    unittest.main()
