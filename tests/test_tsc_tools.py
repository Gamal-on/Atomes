"""Tests for Benchmark_ORCA/tsc_tools.py (synthetic and real urea_ref.tsc)."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from Benchmark_ORCA.tsc_tools import compare_with_tsc, load_tsc, validate_tsc

REPO_ROOT = Path(__file__).resolve().parent.parent


class TestTSCTools(unittest.TestCase):
    def test_load_tsc_synthetic_expanded_and_matrices(self) -> None:
        sample = (
            "TITLE: synthetic_test\n"
            "SYMM: 1 0 0 0 1 0 0 0 1 ; -1 0 0 0 -1 0 0 0 1\n"
            "SCATTERERS: C1 O1\n"
            "DATA:\n"
            "0 0 1 5.0,0.1 7.5,-0.2\n"
            "-10-2-1 1.2,0.05 1.8,-0.03\n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "sample.tsc"
            path.write_text(sample, encoding="utf-8")
            tsc = load_tsc(path)

        self.assertEqual(tsc.atom_labels, ["C1", "O1"])
        self.assertEqual(tsc.symm_mode, "matrices")
        self.assertEqual(len(tsc.symm_matrices), 2)
        self.assertEqual(tsc.n_reflections, 2)
        self.assertEqual(tsc.factors[(0, 0, 1)]["C1"], complex(5.0, 0.1))
        self.assertEqual(tsc.factors[(-10, -2, -1)]["O1"], complex(1.8, -0.03))

    def test_compare_with_tsc_exact_and_phase_inversion(self) -> None:
        tsc = load_tsc(REPO_ROOT / "Benchmark_ORCA" / "nosphera2" / "urea_ref.tsc")
        summary = validate_tsc(tsc)
        self.assertEqual(summary["n_reflections"], 1045)
        self.assertEqual(summary["atom_labels"], ["C1", "O1", "N1", "H1", "H2"])
        self.assertTrue(summary["all_finite"])
        self.assertTrue(summary["physical_decay_ok"])

        # Exact copy -> zero error
        rep_exact = compare_with_tsc(tsc.factors, tsc)
        self.assertAlmostEqual(rep_exact["global"]["max_abs_err"], 0.0, places=15)
        self.assertAlmostEqual(rep_exact["global"]["r_factor"], 0.0, places=15)

        # Complex-conjugated copy -> non-zero error without flag, zero with conjugate_computed=True
        conj = {
            hkl: {lbl: val.conjugate() for lbl, val in atoms.items()}
            for hkl, atoms in tsc.factors.items()
        }
        rep_wrong = compare_with_tsc(conj, tsc, conjugate_computed=False)
        self.assertGreater(rep_wrong["global"]["max_abs_err"], 0.1)
        rep_fixed = compare_with_tsc(conj, tsc, conjugate_computed=True)
        self.assertAlmostEqual(rep_fixed["global"]["max_abs_err"], 0.0, places=15)


if __name__ == "__main__":
    unittest.main()
