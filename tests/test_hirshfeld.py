"""Tests for Step 2 — Hirshfeld partitioning weights."""

from __future__ import annotations

import unittest

import numpy as np

from Partitioning.calcul_densities import calcul_final_densities
from Partitioning.calcul_weights import hirshfeld_weight


class TestHirshfeldWeights(unittest.TestCase):
    def test_partition_of_unity_and_zero_safety(self) -> None:
        rho_1 = np.array([1.0, 0.25, 0.0, 3.0])
        rho_2 = np.array([3.0, 0.75, 0.0, 1.0])
        rho_promol = rho_1 + rho_2

        atom_dict = {
            1: {"element": "C", "rho": rho_1},
            2: {"element": "O", "rho": rho_2},
        }
        res = hirshfeld_weight(atom_dict, rho_promol)

        w1 = res[1]["hirshfeld_weight"]
        w2 = res[2]["hirshfeld_weight"]

        np.testing.assert_allclose(w1, [0.25, 0.25, 0.0, 0.75])
        np.testing.assert_allclose(w2, [0.75, 0.75, 0.0, 0.25])
        # Partition of unity where promolecule density > 0
        mask = rho_promol > 0
        np.testing.assert_allclose(w1[mask] + w2[mask], 1.0)
        # Zero where promolecule density is zero (no NaN / Inf)
        self.assertTrue(np.all(np.isfinite(w1)))
        self.assertTrue(np.all(np.isfinite(w2)))
        self.assertEqual(w1[2], 0.0)
        self.assertEqual(w2[2], 0.0)

    def test_bounds_non_negative(self) -> None:
        rng = np.random.default_rng(42)
        rhos = [rng.uniform(0.0, 5.0, size=100) for _ in range(4)]
        promol = sum(rhos)
        atom_dict = {i + 1: {"element": "X", "rho": r} for i, r in enumerate(rhos)}
        hirshfeld_weight(atom_dict, promol)

        total = np.zeros(100)
        for data in atom_dict.values():
            w = data["hirshfeld_weight"]
            self.assertTrue(np.all(w >= 0.0))
            self.assertTrue(np.all(w <= 1.0 + 1e-15))
            total += w
        np.testing.assert_allclose(total, 1.0, atol=1e-14)

    def test_calcul_final_densities_sum_matches_molecular_density(self) -> None:
        rho_1 = np.array([1.0, 2.0, 3.0])
        rho_2 = np.array([3.0, 2.0, 1.0])
        rho_mol = np.array([4.5, 3.8, 4.2])
        atom_dict = {
            1: {"element": "C", "rho": rho_1},
            2: {"element": "O", "rho": rho_2},
        }
        hirshfeld_weight(atom_dict, rho_1 + rho_2)
        calcul_final_densities(atom_dict, rho_mol)
        reconstructed = atom_dict[1]["rho_weighted"] + atom_dict[2]["rho_weighted"]
        np.testing.assert_allclose(reconstructed, rho_mol, atol=1e-14)


if __name__ == "__main__":
    unittest.main()
