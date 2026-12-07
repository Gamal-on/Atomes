"""Tests for Step 3 — Wavefunction evaluation and aspherical scattering factors."""

from __future__ import annotations

import json
import math
import unittest
from pathlib import Path

import numpy as np

from Benchmark_ORCA.tsc_tools import compare_with_tsc, load_tsc
from Calculs.poids import compute_grid_weights
from Diffusion.scattering_factors import (
    compute_scattering_factors,
    compute_total_electrons,
    evaluate_wfn_density,
    hkl_to_q_vectors,
    load_radial_promolecule_densities,
    parse_wfn,
)
from Extract_Parameters.extract_centers_atoms import extract_centers_atoms
from Grid.becke_grid import generate_grid
from Partitioning.calcul_weights import hirshfeld_weight

REPO_ROOT = Path(__file__).resolve().parent.parent


class TestDiffusionScatteringFactors(unittest.TestCase):
    def test_analytical_gaussian_fourier_transform(self) -> None:
        # For rho(r) = (alpha/pi)^(3/2) * exp(-alpha * |r - r0|^2),
        # integral rho(r) exp(i Q.(r - r0)) d^3r = exp(-|Q|^2 / (4 alpha))
        alpha = 1.5
        r0 = np.array([0.3, -0.5, 0.8])
        grid_atoms = {1: {"element": "C", "Z": 6.0, "center": r0}}
        _, pts = generate_grid(grid_atoms, n_radial=40, lebedev_order=29)
        w = compute_grid_weights(grid_atoms, pts, n_radial=40, lebedev_order=29)

        r2 = np.sum((pts - r0) ** 2, axis=1)
        rho = ((alpha / math.pi) ** 1.5) * np.exp(-alpha * r2)

        atom_dict = {1: {"element": "C", "hirshfeld_weight": np.ones(len(pts))}}
        hkls = [(0, 0, 0), (1, 0, 0), (0, 2, -1), (2, -1, 3)]
        q_vecs = np.array(
            [
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 2.0, -1.0],
                [1.5, -0.7, 2.1],
            ],
            dtype=float,
        )
        compute_scattering_factors(pts, w, rho, atom_dict, [r0], hkls, q_vecs, sign=+1)

        fj = atom_dict[1]["f_j"]
        for hkl, q in zip(hkls, q_vecs, strict=True):
            exact = math.exp(-float(np.dot(q, q)) / (4.0 * alpha))
            self.assertLess(abs(fj[hkl] - exact), 1e-7)

    def test_urea_electron_conservation_and_nosphera2_agreement(self) -> None:
        wfn_path = REPO_ROOT / "Multiwfn_Data" / "urea.txt"
        iso_dir = REPO_ROOT / "Multiwfn_Data" / "Isolated_Densities"
        tsc_path = REPO_ROOT / "Benchmark_ORCA" / "nosphera2" / "urea_ref.tsc"
        meta_path = REPO_ROOT / "Benchmark_ORCA" / "transform_meta.json"

        wfn = parse_wfn(wfn_path)
        self.assertEqual(len(wfn.elements), 8)
        self.assertEqual(len(wfn.mo_occupations), 16)

        _, base_atoms = extract_centers_atoms(wfn_path)
        _, pts = generate_grid(base_atoms, n_radial=35, lebedev_order=29)
        w = compute_grid_weights(base_atoms, pts, n_radial=35, lebedev_order=29)
        rho_mol = evaluate_wfn_density(wfn, pts)

        atom_dict, rho_promol = load_radial_promolecule_densities(iso_dir, wfn, pts)
        hirshfeld_weight(atom_dict, rho_promol)

        pops = compute_total_electrons(pts, w, rho_mol, atom_dict)
        self.assertAlmostEqual(pops["total"], 32.0, places=3)

        # Benchmark a representative subset of reflections against NoSpherA2
        tsc = load_tsc(tsc_path)
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
        rot = np.asarray(meta["rotation_mol_to_crystal"], dtype=float)
        cell_abc = tuple(meta["cell_angstrom"])

        sample_hkls = sorted(tsc.factors.keys())[::10]
        q_vecs = hkl_to_q_vectors(
            sample_hkls, cell_abc, rotation_mol_to_crystal=rot, in_bohr=True
        )
        compute_scattering_factors(
            pts, w, rho_mol, atom_dict, wfn.centers_bohr, sample_hkls, q_vecs, sign=+1
        )

        fj_comp = {
            hkl: {
                "C1": atom_dict[1]["f_j"][hkl],
                "O1": atom_dict[2]["f_j"][hkl],
                "N1": atom_dict[3]["f_j"][hkl],
                "H1": atom_dict[4]["f_j"][hkl],
                "H2": atom_dict[5]["f_j"][hkl],
            }
            for hkl in sample_hkls
        }
        report = compare_with_tsc(fj_comp, tsc, conjugate_computed=False)
        self.assertLess(report["global"]["r_factor"], 0.005)
        self.assertLess(report["per_atom"]["O1"]["r_factor"], 0.003)
        self.assertLess(report["per_atom"]["C1"]["r_factor"], 0.003)


if __name__ == "__main__":
    unittest.main()
