"""Tests for Step 6 — Residual density parsers and 3D Fourier synthesis."""

from __future__ import annotations

import importlib.util
import math
import tempfile
import unittest
from pathlib import Path

import numpy as np

from Residual_Densities.fourier_map import (
    BOHR_TO_ANGSTROM,
    build_delta_f_from_crystal_dicts,
    compute_residual_density_3d,
    compute_residual_from_density_grid,
    evaluate_fourier_density_at_points,
    load_gaussian_cube,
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

    def test_multi_cell_and_arbitrary_bounds_non_periodic(self) -> None:
        a, b, c = 4.0, 4.0, 4.0
        vol = a * b * c
        # Multi-cell 2x2x1 must exactly duplicate the 1x1x1 periodic cell
        _, _, _, v1 = compute_residual_density_3d(
            {(1, 0, 0): complex(2.0, 0.5)}, cell_abc=(a, b, c), pas_cible=0.5, n_cells=(1, 1, 1)
        )
        x2, y2, z2, v2 = compute_residual_density_3d(
            {(1, 0, 0): complex(2.0, 0.5)}, cell_abc=(a, b, c), pas_cible=0.5, n_cells=(2, 2, 1)
        )
        nx, ny, nz = v1.shape
        self.assertEqual(v2.shape, (2 * nx, 2 * ny, nz))
        np.testing.assert_allclose(v2[:nx, :ny, :], v1, atol=1e-13)
        np.testing.assert_allclose(v2[nx:, ny:, :], v1, atol=1e-13)

        # Arbitrary box + non-integer wavevector h = 0.5 (non-periodic over 1 cell!)
        xb, yb, zb, vb = compute_residual_density_3d(
            {(0.5, 0.0, 0.0): complex(3.0, 0.0)},
            cell_abc=(a, b, c),
            pas_cible=0.5,
            bounds=((-2.0, 6.0), (0.0, 2.0), (0.0, 2.0)),
        )
        expected = (2.0 * 3.0 / vol) * np.cos(2.0 * math.pi * 0.5 * xb / a)
        np.testing.assert_allclose(vb, expected, atol=1e-13)
        # Pointwise evaluator must match 3D grid identically
        pts = np.stack([xb, yb, zb], axis=-1)
        v_pts = evaluate_fourier_density_at_points(
            {(0.5, 0.0, 0.0): complex(3.0, 0.0)}, pts, cell_abc=(a, b, c), exclude_origin=True
        )
        np.testing.assert_allclose(v_pts, vb, atol=1e-13)

    def test_non_periodic_direct_density_grid_and_cube_loader(self) -> None:
        # Non-periodic experimental density = model + localized Gaussian defect (scaled by 2.5)
        xs = np.linspace(-3.0, 5.0, 12)
        ys = np.linspace(-2.0, 4.0, 10)
        zs = np.linspace(-1.0, 3.0, 8)
        xg, yg, zg = np.meshgrid(xs, ys, zs, indexing="ij")
        pts = np.stack([xg, yg, zg], axis=-1)

        f_model = {(0, 0, 0): complex(64.0, 0.0), (1, 0, 0): complex(8.0, 0.0)}
        rho_model = evaluate_fourier_density_at_points(f_model, pts, exclude_origin=False)
        defect = 0.25 * np.exp(-((xg - 1.2) ** 2 + (yg - 0.5) ** 2 + (zg - 0.8) ** 2))
        rho_exp = 2.5 * (rho_model + defect)

        delta_rho, stats = compute_residual_from_density_grid(
            rho_exp=rho_exp,
            points_ang=pts,
            f_calc=f_model,
            fit_scale=True,
        )
        self.assertAlmostEqual(stats["scale"], 2.5, delta=0.05)
        self.assertGreater(stats["max_e_per_ang3"], 0.15)
        self.assertEqual(delta_rho.shape, rho_model.shape)

        # Synthetic Gaussian .cube file check (2x2x2 voxels, 1 atom)
        cube_text = "\n".join([
            "Synthetic cube",
            "Test density",
            "  1  0.0  0.0  0.0",
            "  2  1.0  0.0  0.0",
            "  2  0.0  1.0  0.0",
            "  2  0.0  0.0  1.0",
            "  6  6.0  0.0  0.0  0.0",
            "1.0 2.0",
            "3.0 4.0",
            "5.0 6.0",
            "7.0 8.0",
        ])
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "test.cube"
            p.write_text(cube_text, encoding="utf-8")
            c_pts, c_vals = load_gaussian_cube(p, convert_to_angstrom=True)

        self.assertEqual(c_pts.shape, (2, 2, 2, 3))
        self.assertEqual(c_vals.shape, (2, 2, 2))
        np.testing.assert_allclose(c_pts[1, 1, 1], [BOHR_TO_ANGSTROM] * 3, atol=1e-12)
        self.assertAlmostEqual(float(c_vals[0, 0, 0]), 1.0 / (BOHR_TO_ANGSTROM**3), places=8)


if __name__ == "__main__":
    unittest.main()
