"""End-to-end tests covering the full pipeline (Steps 1 -> 6) and CRYSTAL14-geometry benchmark."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

import numpy as np

from Benchmark_ORCA.tsc_tools import load_tsc, validate_tsc
from main import run_pipeline
from Residual_Densities.fourier_map import expand_reflections_by_symmetry
from Structure_Factors.structure_factors import P421M_SYMOPS

REPO_ROOT = Path(__file__).resolve().parent.parent


class TestEndToEndPipeline(unittest.TestCase):
    def test_crystal_geometry_tsc_valid(self) -> None:
        tsc = load_tsc(
            REPO_ROOT / "Benchmark_ORCA" / "nosphera2" / "urea_crystal_geom_ref.tsc"
        )
        summary = validate_tsc(tsc)
        self.assertEqual(summary["n_reflections"], 1045)
        self.assertEqual(summary["atom_labels"], ["C1", "O1", "N1", "H1", "H2"])
        self.assertTrue(summary["all_finite"])
        self.assertTrue(summary["physical_decay_ok"])

    def test_symmetry_expansion_covers_all_octants(self) -> None:
        expanded = expand_reflections_by_symmetry(
            {(1, -2, -3): complex(2.0, -1.0)},
            P421M_SYMOPS,
            phase_sign=-1,
            include_friedel=True,
        )
        # General reflection (h!=k!=0, l!=0) in P -4 21 m + Friedel generates 16 distinct reflections
        self.assertEqual(len(expanded), 16)
        # Friedel symmetry strictly satisfied
        for (h, k, l), val in expanded.items():
            self.assertAlmostEqual(val, expanded[(-h, -k, -l)].conjugate(), places=13)

    def test_full_pipeline_crystal_geometry_end_to_end(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out_npz = Path(tmp) / "test_delta_rho.npz"
            state, metrics = run_pipeline(
                geometry="crystal",
                mode="exp-vs-atome",
                radial_points=30,
                lebedev_order=29,
                pas_cible=0.25,
                output_npz=out_npz,
                verbose=False,
            )
            self.assertTrue(out_npz.exists())
            with np.load(out_npz) as loaded:
                for key in ("x_flat", "y_flat", "z_flat", "v_flat"):
                    self.assertIn(key, loaded)

        self.assertAlmostEqual(metrics["total_electrons"], 32.0, places=2)
        self.assertLess(metrics["benchmark_nosphera2"]["r_factor"], 0.005)
        self.assertAlmostEqual(metrics["F000_static"], 64.0, places=2)
        self.assertLess(metrics["vs_crystal14_static"]["r1_amplitude"], 0.015)
        self.assertLess(metrics["vs_crystal14_static"]["r_complex"], 0.015)
        self.assertLess(metrics["vs_experimental_hkl"]["r1_amplitude"], 0.035)
        self.assertIsNotNone(state.residual_density_grid)
        self.assertAlmostEqual(
            float(np.mean(state.residual_density_grid)), 0.0, places=10
        )


if __name__ == "__main__":
    unittest.main()
