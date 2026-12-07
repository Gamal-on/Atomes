"""Tests for Steps 4 & 5 — Debye–Waller factors and crystal structure factors."""

from __future__ import annotations

import importlib.util
import unittest
from pathlib import Path

import numpy as np

from Benchmark_ORCA.prepare_cif import read_wfn_nuclei, rigid_transform_mol_to_crystal
from Benchmark_ORCA.tsc_tools import load_tsc
from Structure_Factors.structure_factors import (
    BIRKEDAL_123K_U_ANG2,
    compare_structure_factors,
    compute_structure_factors_from_atom_dict,
    compute_structure_factors_from_tsc,
    debye_waller_gram_charlier,
    debye_waller_harmonic,
    expand_asymmetric_unit,
    parse_crystal14_adps,
)

REPO_ROOT = Path(__file__).resolve().parent.parent


def _load_crystal_parser():
    script = (
        REPO_ROOT
        / "Residual_Densities"
        / "Importation facteur de structure théorique et phases.py"
    )
    spec = importlib.util.spec_from_file_location("imp_th", script)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod.parse_structure_factors


class TestDebyeWallerAndStructureFactors(unittest.TestCase):
    def test_expand_asymmetric_unit_gives_16_atoms_p421m(self) -> None:
        atoms_meta = read_wfn_nuclei(REPO_ROOT / "Multiwfn_Data" / "urea.txt")
        _, _, _, coords_fract = rigid_transform_mol_to_crystal(atoms_meta)
        asym = [
            ("C1", "C", coords_fract[0]),
            ("O1", "O", coords_fract[1]),
            ("N1", "N", coords_fract[2]),
            ("H1", "H", coords_fract[3]),
            ("H2", "H", coords_fract[4]),
        ]
        cell_atoms = expand_asymmetric_unit(asym, u_tensors_asym=BIRKEDAL_123K_U_ANG2)
        self.assertEqual(len(cell_atoms), 16)
        counts: dict[str, int] = {}
        for atom in cell_atoms:
            counts[atom.element] = counts.get(atom.element, 0) + 1
            self.assertIsNotNone(atom.u_tensor_ang2)
            # Propagated U tensor remains symmetric positive definite
            np.testing.assert_allclose(atom.u_tensor_ang2, atom.u_tensor_ang2.T, atol=1e-14)
            eigvals = np.linalg.eigvalsh(atom.u_tensor_ang2)
            self.assertTrue(np.all(eigvals > 0.0))
        self.assertEqual(counts, {"C": 2, "O": 2, "N": 4, "H": 8})

    def test_debye_waller_harmonic_and_gram_charlier_limits(self) -> None:
        hkls = np.array([[0, 0, 0], [1, 1, 0], [5, 5, 4]], dtype=float)
        u_c = BIRKEDAL_123K_U_ANG2["C1"]
        t_harm = debye_waller_harmonic(hkls, u_c)
        self.assertAlmostEqual(float(t_harm[0]), 1.0, places=15)
        self.assertGreater(float(t_harm[1]), float(t_harm[2]))
        self.assertTrue(np.all((t_harm > 0.0) & (t_harm <= 1.0)))

        # Zero anharmonic tensors recover the exact harmonic DW factor
        t_gc_zero = debye_waller_gram_charlier(
            hkls, u_c, c_tensor=np.zeros((3, 3, 3)), d_tensor=np.zeros((3, 3, 3, 3))
        )
        np.testing.assert_allclose(t_gc_zero, t_harm, atol=1e-15)

        # Pure order-3 tensor adds an imaginary perturbation for h != 0
        c_tens = np.zeros((3, 3, 3))
        c_tens[0, 0, 0] = 1e-6
        t_gc_3 = debye_waller_gram_charlier(hkls, u_c, c_tensor=c_tens)
        self.assertAlmostEqual(t_gc_3[0].imag, 0.0, places=15)
        self.assertNotEqual(t_gc_3[2].imag, 0.0)

    def test_parse_crystal14_adps(self) -> None:
        adps = parse_crystal14_adps(REPO_ROOT / "Data_FS" / "FS Théorique + Phase.out")
        self.assertEqual(len(adps), 16)
        for u in adps:
            self.assertEqual(u.shape, (3, 3))
            np.testing.assert_allclose(u, u.T, atol=1e-10)
            self.assertTrue(np.all(np.linalg.eigvalsh(u) > 0.0))

    def test_static_structure_factors_from_atom_dict_origin_and_symmetry(self) -> None:
        # Constant atomic charges Z_j -> F(0,0,0) = 2 * 32 = 64;
        # For P -4 21 m, F(h, 0, 0) vanishes when h is odd (2_1 screw axis!)
        atoms_meta = read_wfn_nuclei(REPO_ROOT / "Multiwfn_Data" / "urea.txt")
        _, _, _, coords_fract = rigid_transform_mol_to_crystal(atoms_meta)
        z_vals = [6.0, 8.0, 7.0, 1.0, 1.0, 7.0, 1.0, 1.0]
        hkls = [(0, 0, 0), (1, 0, 0), (-1, 0, 0), (3, 0, 0), (-3, 0, 0), (2, 0, 0), (-2, 0, 0)]
        atom_dict = {
            i + 1: {"element": str(atoms_meta[i]["element"]), "f_j": {h: complex(z_vals[i]) for h in hkls}}
            for i in range(8)
        }
        fs = compute_structure_factors_from_atom_dict(
            atom_dict, coords_fract, [(0, 0, 0), (1, 0, 0), (3, 0, 0), (2, 0, 0)], static=True
        )
        self.assertAlmostEqual(fs[(0, 0, 0)].real, 64.0, places=12)
        self.assertAlmostEqual(fs[(0, 0, 0)].imag, 0.0, places=12)
        # Systematic absences h = 2n + 1 along (h, 0, 0) in P -4 21 m
        self.assertAlmostEqual(abs(fs[(1, 0, 0)]), 0.0, places=10)
        self.assertAlmostEqual(abs(fs[(3, 0, 0)]), 0.0, places=10)
        self.assertGreater(abs(fs[(2, 0, 0)]), 1.0)

    def test_static_tsc_validation_against_crystal14(self) -> None:
        # Validate T = 0 K structure factors built from NoSpherA2 .tsc against CRYSTAL14 static
        # using CRYSTAL14's exact nuclear positions (isolating crystal polarization ~1.5%)
        tsc = load_tsc(REPO_ROOT / "Benchmark_ORCA" / "nosphera2" / "urea_ref.tsc")
        a, b, c = 5.578, 5.578, 4.686
        asym_cryst = [
            ("C1", "C", [0.0 / a, 2.789 / b, 1.538 / c]),
            ("O1", "O", [0.0 / a, 2.789 / b, (-1.892 + c) / c]),
            ("N1", "N", [0.807 / a, (-1.982 + b) / b, 0.836 / c]),
            ("H1", "H", [1.426 / a, (-1.363 + b) / b, 1.331 / c]),
            ("H2", "H", [0.798 / a, (-1.991 + b) / b, (-0.163 + c) / c]),
        ]
        cell_atoms = expand_asymmetric_unit(asym_cryst)
        parse_sf = _load_crystal_parser()
        cryst_static = parse_sf(
            str(REPO_ROOT / "Data_FS" / "FS Théorique + Phase.out"), section="static"
        )

        # Select reflections whose 8 symmetry equivalents (or Friedel mates) exist in urea_ref.tsc
        valid_hkls: list[tuple[int, int, int]] = []
        for hkl in sorted(cryst_static.keys()):
            if hkl == (0, 0, 0):
                continue
            ok = True
            for atom in cell_atoms:
                h_rot = tuple(int(round(x)) for x in (atom.symop_rot.T @ np.asarray(hkl, dtype=float)))
                neg_h = (-h_rot[0], -h_rot[1], -h_rot[2])
                if h_rot not in tsc.factors and neg_h not in tsc.factors:
                    ok = False
                    break
            if ok:
                valid_hkls.append(hkl)

        self.assertGreaterEqual(len(valid_hkls), 20)
        f_calc = compute_structure_factors_from_tsc(
            valid_hkls, cell_atoms, tsc.factors, static=True, phase_sign=-1
        )
        stats = compare_structure_factors(f_calc, cryst_static)
        # Isolated-molecule .tsc vs periodic CRYSTAL14 static -> ~1.5% R1 & complex R
        self.assertLess(stats["r1_amplitude"], 0.025)
        self.assertLess(stats["r_complex"], 0.025)


if __name__ == "__main__":
    unittest.main()
