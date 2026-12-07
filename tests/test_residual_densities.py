"""Tests for Step 6 — Residual density parsers and 3D Fourier synthesis."""

from __future__ import annotations

import importlib.util
import math
import unittest
from pathlib import Path

import numpy as np

from Residual_Densities.fourier_map import (
    build_delta_f_from_crystal_dicts,
    compute_residual_density_3d,
    nb_points_periodique,
    reciprocal_basis,
)

REPO_ROOT = Path(__file__).resolve().parent.parent


def _load_module(rel_path: str, name: str):
    spec = importlib.util.spec_from_file_location(name, REPO_ROOT / rel_path)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


class TestResidualDensities(unittest.TestCase):
    def test_nb_points_periodique_shannon_and_even(self) -> None:
        a = 5.578
        hmax = 15
        n = nb_points_periodique(a, hmax, pas_cible=0.10)
        self.assertEqual(n % 2, 0)
        self.assertLessEqual(a / n, 0.10)
        self.assertLess(a / n, a / (2 * hmax))

    def test_reciprocal_basis_tetragonal_orthogonality(self) -> None:
        vol, b1, b2, b3 = reciprocal_basis(5.578, 5.578, 4.686)
        self.assertAlmostEqual(vol, 5.578 * 5.578 * 4.686, places=8)
        np.testing.assert_allclose(b1, [1.0 / 5.578, 0.0, 0.0], atol=1e-14)
        np.testing.assert_allclose(b2, [0.0, 1.0 / 5.578, 0.0], atol=1e-14)
        np.testing.assert_allclose(b3, [0.0, 0.0, 1.0 / 4.686], atol=1e-14)

    def test_fourier_synthesis_exact_single_cosine_and_friedel(self) -> None:
        # F(1,0,0) = A, with Friedel mate F(-1,0,0) = A -> rho(x) = (2A/V) * cos(2*pi*x/a)
        a, b, c = 4.0, 4.0, 4.0
        vol = a * b * c
        amp = 3.5

        # Half-sphere (Friedel completion enabled) vs explicit Friedel pair must match identically!
        x1, y1, z1, rho_half = compute_residual_density_3d(
            {(1, 0, 0): complex(amp, 0.0)},
            cell_abc=(a, b, c),
            pas_cible=0.25,
            apply_friedel_completion=True,
        )
        _, _, _, rho_full = compute_residual_density_3d(
            {(1, 0, 0): complex(amp, 0.0), (-1, 0, 0): complex(amp, 0.0)},
            cell_abc=(a, b, c),
            pas_cible=0.25,
            apply_friedel_completion=True,
        )
        np.testing.assert_allclose(rho_half, rho_full, atol=1e-14)

        expected = (2.0 * amp / vol) * np.cos(2.0 * math.pi * x1 / a)
        np.testing.assert_allclose(rho_half, expected, atol=1e-13)
        # Zero mean over one periodic unit cell (since (0,0,0) is excluded)
        self.assertAlmostEqual(float(np.mean(rho_half)), 0.0, places=13)

    def test_crystal_and_hkl_parsers_and_real_map(self) -> None:
        mod_th = _load_module(
            "Residual_Densities/Importation facteur de structure théorique et phases.py",
            "imp_th_test",
        )
        mod_exp = _load_module(
            "Residual_Densities/Importation facteur de structure expérimentaux.py",
            "imp_exp_test",
        )

        data = mod_th.parse_structure_factors(
            str(REPO_ROOT / "Data_FS" / "FS Théorique + Phase.out"), section="both"
        )
        self.assertGreater(len(data["static"]), 1000)
        self.assertEqual(len(data["static"]), len(data["dynamic"]))
        self.assertAlmostEqual(data["static"][(0, 0, 0)][0], 64.0, places=6)

        hkl_exp = mod_exp.load_hkl(str(REPO_ROOT / "Data_FS" / "FS expérimentaux.hkl"))
        self.assertEqual(len(hkl_exp), 1045)
        self.assertIn((0, 0, -6), hkl_exp)

        # Smoke test 3D residual map on a coarse spacing using real static-vs-dynamic CRYSTAL14 data
        delta_f = build_delta_f_from_crystal_dicts(data["static"], data["dynamic"])
        _, _, _, values = compute_residual_density_3d(delta_f, pas_cible=0.35)
        self.assertTrue(np.all(np.isfinite(values)))
        self.assertAlmostEqual(float(np.mean(values)), 0.0, places=10)
        self.assertGreater(float(np.max(values)), 1.0)


if __name__ == "__main__":
    unittest.main()
