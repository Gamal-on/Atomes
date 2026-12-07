"""End-to-end pipeline for the ``Atome`` project (Steps Extra -> 1 -> 2 -> 3 -> 4 -> 5 -> 6).

Adapted to the ``dev1`` architecture:
- Uses ``state.Grid`` and ``state.ProjectState`` (atomic units in Bohr).
- Uses ``Extract_Parameters.extract_centers_atoms`` for nuclear centers/charges.
- Uses ``Grid.becke_grid.generate_grid`` (element-dependent Bragg–Slater radii ``rm[Z]``)
  and ``Calculs.poids.compute_grid_weights`` (Gauss–Chebyshev × Lebedev × Becke).
- Uses ``Partitioning.calcul_weights.hirshfeld_weight`` and
  ``Partitioning.calcul_densities.calcul_final_densities``.
- Connects seamlessly to ``Diffusion/scattering_factors.py`` (``dict_atom["f_j"]``),
  ``Structure_Factors/structure_factors.py`` (coherent 123 K Birkedal ADPs in :math:`P\\bar{4}2_1m`),
  and ``Residual_Densities/fourier_map.py`` (3D periodic :math:`\\Delta\\rho` map).

Usage examples::

    python main.py
    python main.py --mode exp-vs-atome --geometry crystal --radial 40 --lebedev 29
    python main.py --mode crystal-vs-atome --geometry crystal
    python main.py --mode static-vs-dyn --geometry gas
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import sys
from pathlib import Path

import numpy as np

from Benchmark_ORCA.prepare_cif import (
    CRYSTAL14_MOL_A_ANG,
    DEFAULT_CELL_A,
    DEFAULT_CELL_B,
    DEFAULT_CELL_C,
    read_wfn_nuclei,
    rigid_transform_mol_to_crystal,
)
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
from Extract_Parameters.extract_eletronic_densities import load_electronic_density
from Extract_Parameters.extract_promolecule_density import load_density_promolecule
from Grid.becke_grid import generate_grid
from Partitioning.calcul_densities import calcul_final_densities
from Partitioning.calcul_weights import hirshfeld_weight
from Residual_Densities.fourier_map import (
    compute_residual_density_3d,
    expand_reflections_by_symmetry,
)
from state import Grid, ProjectState
from Structure_Factors.structure_factors import (
    BIRKEDAL_123K_U_ANG2,
    P421M_SYMOPS,
    compare_structure_factors,
    compute_structure_factors_from_atom_dict,
)

REPO_ROOT = Path(__file__).resolve().parent
CELL_ABC = (DEFAULT_CELL_A, DEFAULT_CELL_B, DEFAULT_CELL_C)

# Exposed at module level for dev1 compatibility (e.g. conftest.py)
state = ProjectState()


def _load_script_module(rel_path: str, module_name: str):
    spec = importlib.util.spec_from_file_location(module_name, REPO_ROOT / rel_path)
    if spec is None or spec.loader is None:
        msg = f"Unable to load module from {rel_path}"
        raise ImportError(msg)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def load_multiwfn_state(
    n_radial: int = 19,
    lebedev_order: int = 53,
) -> ProjectState:
    """Load the precomputed Multiwfn state (exact ``dev1`` Step 1–3 workflow)."""
    st = ProjectState()
    st.centers, st.atom_dict = extract_centers_atoms(
        REPO_ROOT / "Multiwfn_Data" / "urea.txt"
    )
    for density_file in sorted(
        (REPO_ROOT / "Multiwfn_Data" / "Isolated_Densities").glob("*.txt")
    ):
        st.atom_dict = load_electronic_density(str(density_file), st.atom_dict)

    st.promolecule_density = load_density_promolecule(
        str(REPO_ROOT / "Multiwfn_Data" / "urea_promolecule_density.txt")
    )
    cart_array, grid_pts = generate_grid(st.atom_dict, n_radial, lebedev_order)
    st.grid = Grid(
        points=grid_pts,
        cart_array=cart_array,
        n_radial=n_radial,
        lebedev_order=lebedev_order,
    )
    st.atom_dict = hirshfeld_weight(st.atom_dict, st.promolecule_density)
    return st


def run_pipeline(
    geometry: str = "crystal",
    mode: str = "exp-vs-atome",
    radial_points: int = 40,
    lebedev_order: int = 29,
    pas_cible: float = 0.15,
    n_cells: tuple[int, int, int] = (1, 1, 1),
    bounds: tuple[tuple[float, float], tuple[float, float], tuple[float, float]]
    | None = None,
    output_npz: Path | str | None = None,
    verbose: bool = True,
) -> tuple[ProjectState, dict[str, object]]:
    """Run Steps Extra -> 1 -> 2 -> 3 -> 4 -> 5 -> 6 using the ``dev1`` Grid/State API."""
    if sys.stdout.encoding and sys.stdout.encoding.lower() != "utf-8":
        try:
            sys.stdout.reconfigure(encoding="utf-8")
        except Exception:
            pass

    st = ProjectState()
    metrics: dict[str, object] = {"geometry": geometry, "mode": mode}

    # ------------------------------------------------------------------
    # EXTRA : Load wavefunction, centers/charges (dev1), and reflections
    # ------------------------------------------------------------------
    wfn_gas_path = REPO_ROOT / "Multiwfn_Data" / "urea.txt"
    wfn_gas = parse_wfn(wfn_gas_path)

    if geometry == "crystal":
        wfn_path = REPO_ROOT / "Benchmark_ORCA" / "orca" / "urea_crystal_geom.wfn"
        tsc_path = (
            REPO_ROOT / "Benchmark_ORCA" / "nosphera2" / "urea_crystal_geom_ref.tsc"
        )
        wfn = parse_wfn(wfn_path)
        rotation_mol_to_cryst = None  # already in crystal Cartesian frame
        coords_fract = np.array(
            [
                [xyz[0] / CELL_ABC[0], xyz[1] / CELL_ABC[1], xyz[2] / CELL_ABC[2]]
                for _, _, xyz in CRYSTAL14_MOL_A_ANG
            ],
            dtype=float,
        )
    elif geometry == "gas":
        wfn_path = wfn_gas_path
        tsc_path = REPO_ROOT / "Benchmark_ORCA" / "nosphera2" / "urea_ref.tsc"
        wfn = wfn_gas
        meta = json.loads(
            (REPO_ROOT / "Benchmark_ORCA" / "transform_meta.json").read_text(
                encoding="utf-8"
            )
        )
        rotation_mol_to_cryst = np.asarray(
            meta["rotation_mol_to_crystal"], dtype=float
        )
        atoms_meta = read_wfn_nuclei(wfn_gas_path)
        _, _, _, coords_fract = rigid_transform_mol_to_crystal(atoms_meta)
    else:
        msg = f"Unsupported geometry {geometry!r}; expected 'crystal' or 'gas'."
        raise ValueError(msg)

    st.centers, base_atom_dict = extract_centers_atoms(wfn_path)

    mod_th = _load_script_module(
        "Residual_Densities/Importation facteur de structure théorique et phases.py",
        "atome_imp_th",
    )
    mod_exp = _load_script_module(
        "Residual_Densities/Importation facteur de structure expérimentaux.py",
        "atome_imp_exp",
    )
    crystal_out = REPO_ROOT / "Data_FS" / "FS Théorique + Phase.out"
    exp_hkl_path = REPO_ROOT / "Data_FS" / "FS expérimentaux.hkl"

    cryst_data = mod_th.parse_structure_factors(str(crystal_out), section="both")
    cryst_static = cryst_data["static"]
    cryst_dynamic = cryst_data["dynamic"]
    exp_hkl = mod_exp.load_hkl(str(exp_hkl_path))

    # Target reflections = ALL 1045 3D experimental reflections + (0,0,0)
    target_hkls = sorted(set(exp_hkl.keys()) | {(0, 0, 0)})
    needed_hkls_set = set(target_hkls)
    for h, k, l in target_hkls:
        needed_hkls_set.add((-h, k, -l))
    needed_hkls = sorted(needed_hkls_set)

    # ------------------------------------------------------------------
    # STEP 1 (GRILLE) : dev1 Grid.becke_grid + Calculs.poids (Bragg-Slater)
    # ------------------------------------------------------------------
    cart_array, pts = generate_grid(base_atom_dict, radial_points, lebedev_order)
    weights = compute_grid_weights(
        base_atom_dict,
        pts,
        n_radial=radial_points,
        lebedev_order=lebedev_order,
        k=3,
        adjust=True,
    )
    st.grid = Grid(
        points=pts,
        cart_array=cart_array,
        n_radial=radial_points,
        lebedev_order=lebedev_order,
        weights=weights,
    )
    metrics["n_grid_points"] = int(st.grid.n_points)

    # ------------------------------------------------------------------
    # STEP 2 (HAR) : Molecular density, Hirshfeld weights & rho_weighted
    # ------------------------------------------------------------------
    rho_mol = evaluate_wfn_density(wfn, pts)
    st.molecular_density = rho_mol
    atom_dict, rho_promol = load_radial_promolecule_densities(
        REPO_ROOT / "Multiwfn_Data" / "Isolated_Densities",
        wfn,
        pts,
        isolated_centers_bohr=wfn_gas.centers_bohr,
    )
    hirshfeld_weight(atom_dict, rho_promol)
    calcul_final_densities(atom_dict, rho_mol)
    st.atom_dict = atom_dict
    st.promolecule_density = rho_promol

    populations = compute_total_electrons(pts, weights, rho_mol, atom_dict)
    metrics["total_electrons"] = populations["total"]
    metrics["atomic_populations"] = {
        k: v for k, v in populations.items() if k != "total"
    }

    # ------------------------------------------------------------------
    # STEP 3 (DIFFUSION) : Aspherical scattering factors dict_atom["f_j"]
    # ------------------------------------------------------------------
    q_vecs = hkl_to_q_vectors(
        needed_hkls,
        CELL_ABC,
        rotation_mol_to_crystal=rotation_mol_to_cryst,
        in_bohr=True,
    )
    compute_scattering_factors(
        pts,
        weights,
        rho_mol,
        atom_dict,
        wfn.centers_bohr,
        needed_hkls,
        q_vecs,
        sign=+1,
    )

    if tsc_path.exists():
        tsc = load_tsc(tsc_path)
        common_tsc = sorted(set(needed_hkls) & set(tsc.factors.keys()))
        fj_comp = {
            hkl: {
                "C1": atom_dict[1]["f_j"][hkl],
                "O1": atom_dict[2]["f_j"][hkl],
                "N1": atom_dict[3]["f_j"][hkl],
                "H1": atom_dict[4]["f_j"][hkl],
                "H2": atom_dict[5]["f_j"][hkl],
            }
            for hkl in common_tsc
        }
        metrics["benchmark_nosphera2"] = compare_with_tsc(
            fj_comp, tsc, conjugate_computed=False
        )["global"]

    # ------------------------------------------------------------------
    # STEPS 4 & 5 (DW + STRUCTURE) : Static (0 K) & Dynamic (123 K) F(h,k,l)
    # ------------------------------------------------------------------
    # Birkedal et al. (2004) 123 K ADPs — coherent temperature with FS expérimentaux.hkl
    u_c1 = BIRKEDAL_123K_U_ANG2["C1"]
    u_o1 = BIRKEDAL_123K_U_ANG2["O1"]
    u_n1 = BIRKEDAL_123K_U_ANG2["N1"]
    u_h1 = BIRKEDAL_123K_U_ANG2["H1"]
    u_h2 = BIRKEDAL_123K_U_ANG2["H2"]
    r8 = P421M_SYMOPS[7][0]

    if geometry == "crystal":
        u_mol_a = {
            1: u_c1,
            2: u_o1,
            3: u_n1,
            4: u_h1,
            5: u_h2,
            6: r8 @ u_n1 @ r8.T,
            7: r8 @ u_h1 @ r8.T,
            8: r8 @ u_h2 @ r8.T,
        }
    else:
        u_mol_a = {
            1: u_c1,
            2: u_o1,
            3: u_n1,
            4: u_h1,
            5: u_h2,
            6: r8 @ u_n1 @ r8.T,
            7: r8 @ u_h2 @ r8.T,
            8: r8 @ u_h1 @ r8.T,
        }

    f_static = compute_structure_factors_from_atom_dict(
        atom_dict,
        coords_fract,
        target_hkls,
        cell_abc=CELL_ABC,
        static=True,
        include_molecule_b=True,
        phase_sign=-1,
    )
    f_dynamic = compute_structure_factors_from_atom_dict(
        atom_dict,
        coords_fract,
        target_hkls,
        cell_abc=CELL_ABC,
        static=False,
        u_tensors_mol_a=u_mol_a,
        include_molecule_b=True,
        phase_sign=-1,
    )
    st.structure_factors_static = f_static
    st.structure_factors_dynamic = f_dynamic

    cryst_static_aligned: dict[tuple[int, int, int], complex] = {}
    cryst_dynamic_aligned: dict[tuple[int, int, int], complex] = {}
    for hkl in target_hkls:
        neg = (-hkl[0], -hkl[1], -hkl[2])
        if hkl in cryst_static:
            cryst_static_aligned[hkl] = complex(
                cryst_static[hkl][0], cryst_static[hkl][1]
            )
            cryst_dynamic_aligned[hkl] = complex(
                cryst_dynamic[hkl][0], cryst_dynamic[hkl][1]
            )
        elif neg in cryst_static:
            cryst_static_aligned[hkl] = complex(
                cryst_static[neg][0], -cryst_static[neg][1]
            )
            cryst_dynamic_aligned[hkl] = complex(
                cryst_dynamic[neg][0], -cryst_dynamic[neg][1]
            )

    metrics["F000_static"] = float(f_static[(0, 0, 0)].real)
    metrics["vs_crystal14_static"] = compare_structure_factors(
        f_static, cryst_static_aligned
    )
    metrics["vs_crystal14_dynamic"] = compare_structure_factors(
        f_dynamic, cryst_dynamic_aligned
    )

    exp_keys = [h for h in target_hkls if h != (0, 0, 0) and exp_hkl[h][0] > 0.0]
    f_exp_amp = np.array([math.sqrt(exp_hkl[h][0]) for h in exp_keys], dtype=float)
    f_dyn_amp = np.array([abs(f_dynamic[h]) for h in exp_keys], dtype=float)
    scale_k = float(np.dot(f_exp_amp, f_dyn_amp) / np.dot(f_dyn_amp, f_dyn_amp))
    r1_exp = float(np.sum(np.abs(f_exp_amp / scale_k - f_dyn_amp)) / np.sum(f_dyn_amp))
    metrics["vs_experimental_hkl"] = {
        "n_reflections": len(exp_keys),
        "scale_k": scale_k,
        "r1_amplitude": r1_exp,
    }

    # ------------------------------------------------------------------
    # STEP 6 (CARTE) : 3D periodic residual electron density Delta_rho
    # ------------------------------------------------------------------
    delta_f: dict[tuple[int, int, int], complex] = {}
    if mode == "exp-vs-atome":
        for h in exp_keys:
            f_calc = f_dynamic[h]
            phi = math.atan2(f_calc.imag, f_calc.real)
            amp_obs = math.sqrt(exp_hkl[h][0]) / scale_k
            delta_f[h] = (amp_obs - abs(f_calc)) * complex(math.cos(phi), math.sin(phi))
    elif mode == "crystal-vs-atome":
        for h, f_cr in cryst_dynamic_aligned.items():
            if h == (0, 0, 0):
                continue
            delta_f[h] = f_cr - f_dynamic[h]
    elif mode == "static-vs-dyn":
        for h in target_hkls:
            if h == (0, 0, 0):
                continue
            f_d = f_dynamic[h]
            phi = math.atan2(f_d.imag, f_d.real)
            delta_f[h] = (abs(f_static[h]) - abs(f_d)) * complex(
                math.cos(phi), math.sin(phi)
            )
    else:
        msg = f"Unsupported mode {mode!r}."
        raise ValueError(msg)

    delta_f_full = expand_reflections_by_symmetry(
        delta_f, P421M_SYMOPS, phase_sign=-1, include_friedel=True
    )
    x_grid, y_grid, z_grid, values = compute_residual_density_3d(
        delta_f_full,
        cell_abc=CELL_ABC,
        pas_cible=pas_cible,
        fourier_sign=+1,
        apply_friedel_completion=False,
        n_cells=n_cells,
        bounds=bounds,
    )
    st.residual_density_grid = values
    metrics["n_expanded_reflections"] = len(delta_f_full)

    idx_max = np.unravel_index(int(np.argmax(values)), values.shape)
    idx_min = np.unravel_index(int(np.argmin(values)), values.shape)
    metrics["residual_map"] = {
        "grid_shape": list(values.shape),
        "max_e_per_ang3": float(values[idx_max]),
        "max_coords_ang": [
            float(x_grid[idx_max]),
            float(y_grid[idx_max]),
            float(z_grid[idx_max]),
        ],
        "min_e_per_ang3": float(values[idx_min]),
        "min_coords_ang": [
            float(x_grid[idx_min]),
            float(y_grid[idx_min]),
            float(z_grid[idx_min]),
        ],
        "rms_e_per_ang3": float(np.sqrt(np.mean(values**2))),
    }

    if output_npz is not None:
        out_path = Path(output_npz)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        np.savez(
            out_path,
            x_flat=x_grid.ravel(),
            y_flat=y_grid.ravel(),
            z_flat=z_grid.ravel(),
            v_flat=values.ravel(),
        )
        metrics["output_npz"] = str(out_path)

    if verbose:
        _print_summary(metrics)

    return st, metrics


def _print_summary(metrics: dict[str, object]) -> None:
    print("=" * 68)
    print(
        f"PIPELINE ATOME (1 -> 6, dev1 Grid) | geometry={metrics['geometry']} | mode={metrics['mode']}"
    )
    print("=" * 68)
    print(
        f"[1-2] Grille & HAR   : {metrics['n_grid_points']} pts | "
        f"Total electrons = {metrics['total_electrons']:.6f} e-"
    )
    if "benchmark_nosphera2" in metrics:
        bn = metrics["benchmark_nosphera2"]
        print(
            f"[3]   Diffusion      : vs NoSpherA2 R(f_j) = {bn['r_factor'] * 100:.3f} % "
            f"(RMS = {bn['rms_err']:.5f} e-)"
        )
    st = metrics["vs_crystal14_static"]
    dy = metrics["vs_crystal14_dynamic"]
    ex = metrics["vs_experimental_hkl"]
    print(
        f"[4-5] Structure 0 K  : F(0,0,0) = {metrics['F000_static']:.4f} | "
        f"vs CRYSTAL14 static  R1 = {st['r1_amplitude'] * 100:.2f} %, "
        f"R_complex = {st['r_complex'] * 100:.2f} % ({st['n_reflections']} refl.)"
    )
    print(
        f"[4-5] Structure 123K : "
        f"vs Exp (.hkl, 123K) R1 = {ex['r1_amplitude'] * 100:.2f} % "
        f"(k = {ex['scale_k']:.4f}, {ex['n_reflections']} refl.)"
    )
    print(
        f"[4-5] Info CRYSTAL14 : "
        f"vs CRYSTAL14 dyn (148K, ADP mol B non tournes) R1 = {dy['r1_amplitude'] * 100:.2f} %"
    )
    rm = metrics["residual_map"]
    print(
        f"[6]   Carte 3D       : grille {tuple(rm['grid_shape'])} | "
        f"min = {rm['min_e_per_ang3']:+.4f}, max = {rm['max_e_per_ang3']:+.4f}, "
        f"RMS = {rm['rms_e_per_ang3']:.4f} e/Å³"
    )
    if "output_npz" in metrics:
        print(f"      Sauvegardee    : {metrics['output_npz']}")
    print("=" * 68)


def _build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Execute le pipeline complet Atome (Etapes 1 a 6, architecture dev1)."
    )
    parser.add_argument(
        "--geometry",
        choices=("crystal", "gas"),
        default="crystal",
        help="Geometrie moleculaire (default: crystal = geometrie exacte CRYSTAL14).",
    )
    parser.add_argument(
        "--mode",
        choices=("exp-vs-atome", "crystal-vs-atome", "static-vs-dyn"),
        default="exp-vs-atome",
        help="Type de carte de densite residuelle 3D (default: exp-vs-atome).",
    )
    parser.add_argument("--radial", type=int, default=40, help="Points radiaux P.")
    parser.add_argument(
        "--lebedev", type=int, default=29, help="Ordre de Lebedev (7,15,29,53,101)."
    )
    parser.add_argument(
        "--pas", type=float, default=0.15, help="Pas cible de la carte 3D en Angstrom."
    )
    parser.add_argument(
        "--cells",
        type=int,
        nargs=3,
        default=(1, 1, 1),
        metavar=("NX", "NY", "NZ"),
        help="Nombre de mailles le long de (a, b, c) (default: 1 1 1).",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=REPO_ROOT / "Residual_Densities" / "delta_rho_pipeline.npz",
        help="Chemin du fichier .npz de sortie (compatible Plot 3D.py).",
    )
    return parser


if __name__ == "__main__":
    args = _build_arg_parser().parse_args()
    state, _ = run_pipeline(
        geometry=args.geometry,
        mode=args.mode,
        radial_points=args.radial,
        lebedev_order=args.lebedev,
        pas_cible=args.pas,
        n_cells=tuple(args.cells),
        output_npz=args.output,
        verbose=True,
    )
