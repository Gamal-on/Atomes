"""Vérification des facteurs de diffusion atomiques (diffusion_factors/calcul.py).

Lancer : python diffusion_factors/test_calcul.py
    ou : pytest diffusion_factors/test_calcul.py
"""

import sys
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

ATOMES_DIR = Path(__file__).resolve().parent.parent
if str(ATOMES_DIR) not in sys.path:
    sys.path.append(str(ATOMES_DIR))

from becke_grid.becke_grid import generate_grid
from diffusion_factors.calcul import form_factor, total_weights
from extract_parameters.extract_centers_atoms import extract_centers_atoms
from extract_parameters.extract_electronic_densities import load_electronic_density
from extract_parameters.extract_promolecule_density import load_density_promolecule
from hirshfeld_partitioning.calcul_weights import hirshfeld_weight
from parameters.constants import BOHR_TO_ANGSTROM
from parameters.grid import (
    BECKE_N_ITER,
    BRAGG_SLATER_RADII_ANGSTROM,
    LEBEDEV_ORDER,
    N_RADIAL,
    R_M,
)

Q_NORMS = np.array([0.0, 1.0, 2.0, 4.0, 6.0, 8.0, 9.6])

WAASMAIER_KIRFEL: dict[str, tuple[tuple[float, ...], tuple[float, ...], float]] = {
    "H": (
        (0.413048, 0.294953, 0.187491, 0.080701, 0.023736),
        (15.569946, 32.398468, 5.711404, 61.889874, 1.334118),
        0.000049,
    ),
    "C": (
        (2.657506, 1.078079, 1.490909, -4.241070, 0.713791),
        (14.780758, 0.776775, 42.086842, -0.000294, 0.239535),
        4.297983,
    ),
    "N": (
        (11.893780, 3.277479, 1.858092, 0.858927, 0.912985),
        (0.000158, 10.232723, 30.344690, 0.656065, 0.217287),
        -11.80490,
    ),
    "O": (
        (2.960427, 2.508818, 0.637853, 0.722838, 1.142756),
        (14.182259, 5.936858, 0.112726, 34.958481, 0.390240),
        0.027014,
    ),
}


def check_max(name: str, gap: float, tol: float) -> None:
    """Affiche un écart maximal et vérifie qu'il reste sous tol."""
    ok = gap <= tol
    status = "OK  " if ok else "FAUX"
    print(f"  [{status}] {name:<52} écart = {gap:.2e}  (tol {tol:.0e})")
    assert ok, f"{name} : écart {gap:.2e} > {tol:.0e}"


def waasmaier_kirfel(element: str, q_bohr: np.ndarray) -> np.ndarray:
    """Facteur de diffusion atomique sphérique de Waasmaier-Kirfel (1995)."""
    a_vals, b_vals, c_val = WAASMAIER_KIRFEL[element]
    s = q_bohr / (4 * np.pi * BOHR_TO_ANGSTROM)
    f = np.full_like(s, c_val, dtype=float)
    for a_i, b_i in zip(a_vals, b_vals, strict=True):
        f += a_i * np.exp(-b_i * s**2)
    return f


@lru_cache(maxsize=1)
def load_urea_data() -> dict:
    """Charge la géométrie, la grille, les poids totaux et les densités Multiwfn."""
    data_dir = ATOMES_DIR / "multiwfn_data"
    centers, atom_dict = extract_centers_atoms(data_dir / "urea.txt")
    for path in sorted((data_dir / "Isolated_Densities").glob("*.txt")):
        atom_dict = load_electronic_density(path, atom_dict)
    rho_promol = load_density_promolecule(data_dir / "urea_promolecule_density.txt")
    rho_mol = pd.read_csv(
        data_dir / "urea_molecular_density.txt",
        sep=r"\s+",
        skiprows=1,
        header=None,
        usecols=[3],
    ).to_numpy(dtype=float).ravel()

    cart_array, grid, w_quad = generate_grid(atom_dict, R_M, N_RADIAL, LEBEDEV_ORDER)
    radii = np.array(
        [BRAGG_SLATER_RADII_ANGSTROM[a["element"]] for a in atom_dict.values()]
    )
    weights = total_weights(cart_array, w_quad, centers, radii, BECKE_N_ITER)
    atom_dict = hirshfeld_weight(atom_dict, rho_promol)
    for atom in atom_dict.values():
        atom["rho_hirshfeld"] = atom["hirshfeld_weight"] * rho_mol

    return {
        "centers": centers,
        "atom_dict": atom_dict,
        "grid": grid,
        "weights": weights,
        "rho_promol": rho_promol,
        "rho_mol": rho_mol,
    }


def test_analytical_form_factor() -> None:
    """Test 1 : comparaison à une transformée de Fourier analytique sur [0, 9.6]."""
    data = load_urea_data()
    grid, weights, atom_dict = data["grid"], data["weights"], data["atom_dict"]
    q_dir = np.array([0.6, 0.8, 0.0])
    q_vecs = Q_NORMS[:, None] * q_dir

    cases = [
        (1, "C1 1s (a=11.35)", 2.0, 11.35, 1e-4),
        (2, "O2 valence (a=4.50)", 6.0, 4.50, 1e-4),
        (3, "N3 valence (a=3.85)", 5.0, 3.85, 1e-4),
        (4, "H4 1s (a=2.00)", 1.0, 2.00, 1e-3),
    ]
    for num, label, n_elec, alpha, tol in cases:
        center = atom_dict[num]["center"]
        r = np.linalg.norm(grid - center, axis=1)
        rho = n_elec * alpha**3 / (8 * np.pi) * np.exp(-alpha * r)
        f_num = form_factor(rho, center, grid, weights, q_vecs)
        f_exact = n_elec * alpha**4 / (alpha**2 + Q_NORMS**2) ** 2
        check_max(
            f"{label} : max |f_num - f_exact|",
            float(np.abs(f_num - f_exact).max()),
            tol,
        )

    center_c = atom_dict[1]["center"]
    r2 = np.sum((grid - center_c) ** 2, axis=1)
    rho_gauss = (1.0 / np.pi) ** 1.5 * np.exp(-r2)
    f_gauss = form_factor(rho_gauss, center_c, grid, weights, q_vecs)
    f_gauss_exact = np.exp(-(Q_NORMS**2) / 4.0)
    check_max(
        "C1 gaussienne (alpha=1) : max |f_num - f_exact|",
        float(np.abs(f_gauss - f_gauss_exact).max()),
        1e-5,
    )


def test_friedel_symmetry() -> None:
    """Test 2 : loi de Friedel f_j(-q) = conj(f_j(q)) pour des densités réelles."""
    data = load_urea_data()
    grid, weights, atom_dict = data["grid"], data["weights"], data["atom_dict"]
    q_vecs = np.array(
        [[1.2, -0.7, 2.3], [3.5, 4.1, -2.0], [0.0, 6.2, 5.4], [-4.5, 5.2, 6.8]]
    )
    for num in (1, 2, 3, 4):
        atom = atom_dict[num]
        f_plus = form_factor(
            atom["rho_hirshfeld"], atom["center"], grid, weights, q_vecs
        )
        f_minus = form_factor(
            atom["rho_hirshfeld"], atom["center"], grid, weights, -q_vecs
        )
        gap = float(np.abs(f_minus - np.conj(f_plus)).max())
        check_max(f"{atom['element']}{num} Friedel |f(-q) - conj(f(q))|", gap, 1e-13)


def test_phase_shift() -> None:
    """Test 3 : décaler center_j de dR multiplie f_j(q) par exp(-i q.dR)."""
    data = load_urea_data()
    grid, weights, atom_dict = data["grid"], data["weights"], data["atom_dict"]
    q_vecs = np.array([[0.5, 1.0, 2.0], [-2.5, 3.0, 4.5], [4.0, -5.0, 6.0]])
    shift = np.array([0.4, -0.7, 1.1])
    atom = atom_dict[1]

    f_ref = form_factor(atom["rho_hirshfeld"], atom["center"], grid, weights, q_vecs)
    f_shifted = form_factor(
        atom["rho_hirshfeld"], atom["center"] + shift, grid, weights, q_vecs
    )
    expected = f_ref * np.exp(-1j * (q_vecs @ shift))
    check_max(
        "Phase |f(R+dR) - f(R)*exp(-i q.dR)|",
        float(np.abs(f_shifted - expected).max()),
        1e-13,
    )
    check_max(
        "Module invariant ||f(R+dR)| - |f(R)||",
        float(np.abs(np.abs(f_shifted) - np.abs(f_ref)).max()),
        1e-13,
    )


def test_isolated_isotropy_and_reality() -> None:
    """Test 5 : atomes isolés Multiwfn : f(0) = Z, isotropie et Im(f) = 0."""
    data = load_urea_data()
    grid, weights, atom_dict = data["grid"], data["weights"], data["atom_dict"]
    dirs = np.array(
        [
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
        ]
    )
    dirs = dirs / np.linalg.norm(dirs, axis=1, keepdims=True)
    q_iso = np.array([0.0, 1.0, 2.0, 4.0, 8.0, 9.6])

    for num, atom in atom_dict.items():
        curves = np.array(
            [
                form_factor(
                    atom["rho"], atom["center"], grid, weights, q_iso[:, None] * d
                )
                for d in dirs
            ]
        )
        charge_gap = abs(float(curves[0, 0].real) - atom["Z"])
        imag_max = float(np.abs(curves.imag).max())
        label = f"{atom['element']}{num}"
        check_max(f"{label} isolé |f(0) - Z|", charge_gap, 1e-4)
        check_max(f"{label} isolé |Im f| max", imag_max, 2e-3)
        if atom["element"] == "O":
            yz_gap = float(np.abs(curves[1] - curves[2]).max())
            aniso_x = float(np.abs(curves[0] - curves[1]).max())
            print(
                f"  [INFO] {label} atomwfn ROHF : anisotropie x vs y/z = {aniso_x:.2e} e"
            )
            check_max(f"{label} isolé symétrie y/z", yz_gap, 1e-3)
        else:
            anisotropy = float(np.abs(curves - curves[0:1]).max())
            check_max(f"{label} isolé anisotropie max", anisotropy, 2e-3)


def test_waasmaier_kirfel_comparison() -> None:
    """Test 6 : comparaison des f_j isolés Multiwfn aux tables Waasmaier-Kirfel."""
    data = load_urea_data()
    grid, weights, atom_dict = data["grid"], data["weights"], data["atom_dict"]
    q_vecs = Q_NORMS[:, None] * np.array([1.0, 0.0, 0.0])

    for num in (1, 2, 3, 4):
        atom = atom_dict[num]
        el = atom["element"]
        f_num = form_factor(atom["rho"], atom["center"], grid, weights, q_vecs).real
        f_wk = waasmaier_kirfel(el, Q_NORMS)
        diff = np.abs(f_num - f_wk)
        print(
            f"  {el}{num} (q={Q_NORMS.tolist()}): "
            f"Multiwfn={np.round(f_num, 3).tolist()} | WK={np.round(f_wk, 3).tolist()}"
        )
        check_max(
            f"{el}{num} isolé vs Waasmaier-Kirfel (base 6-31G*)",
            float(diff.max()),
            0.15,
        )


def test_hirshfeld_asphericity_and_c2v() -> None:
    """Test 7 : asphéricité des atomes de Hirshfeld et symétrie C2v de l'urée."""
    data = load_urea_data()
    grid, weights, atom_dict = data["grid"], data["weights"], data["atom_dict"]

    q_x = Q_NORMS[:, None] * np.array([1.0, 0.0, 0.0])
    q_z = Q_NORMS[:, None] * np.array([0.0, 0.0, 1.0])

    for num, atom in atom_dict.items():
        fx = form_factor(atom["rho_hirshfeld"], atom["center"], grid, weights, q_x)
        check_max(
            f"{atom['element']}{num} Hirshfeld |Im f(q_x)| (plan x=0)",
            float(np.abs(fx.imag).max()),
            1e-4,
        )

    f_c_x = form_factor(
        atom_dict[1]["rho_hirshfeld"], atom_dict[1]["center"], grid, weights, q_x
    )
    f_c_z = form_factor(
        atom_dict[1]["rho_hirshfeld"], atom_dict[1]["center"], grid, weights, q_z
    )
    asph_c = float(np.abs(f_c_z - f_c_x).max())
    im_o_z = float(
        np.abs(
            form_factor(
                atom_dict[2]["rho_hirshfeld"],
                atom_dict[2]["center"],
                grid,
                weights,
                q_z,
            ).imag
        ).max()
    )
    print(
        f"  [INFO] Asphéricité C1 max |f(q_z)-f(q_x)| = {asph_c:.4f} e, "
        f"max |Im f_O2(q_z)| = {im_o_z:.4f} e"
    )
    assert asph_c > 1e-2, f"Asphéricité C1 trop faible : {asph_c}"
    assert im_o_z > 1e-3, f"Partie imaginaire O2 selon z trop faible : {im_o_z}"

    q_3d = np.array([[1.0, 2.0, 1.5], [0.5, -3.0, 4.0], [2.5, 4.5, -3.5]])
    q_mirror_y = q_3d * np.array([1.0, -1.0, 1.0])
    for a_id, b_id in ((3, 6), (4, 8), (5, 7)):
        fa = form_factor(
            atom_dict[a_id]["rho_hirshfeld"],
            atom_dict[a_id]["center"],
            grid,
            weights,
            q_3d,
        )
        fb = form_factor(
            atom_dict[b_id]["rho_hirshfeld"],
            atom_dict[b_id]["center"],
            grid,
            weights,
            q_mirror_y,
        )
        el = atom_dict[a_id]["element"]
        check_max(
            f"Symétrie C2v {el}{a_id}(q) vs {el}{b_id}(qx,-qy,qz)",
            float(np.abs(fa - fb).max()),
            1e-4,
        )


def test_molecular_reconstruction() -> None:
    """Test 8 : somme cohérente des f_j Hirshfeld = TF directe de rho_mol."""
    data = load_urea_data()
    grid, weights, atom_dict = data["grid"], data["weights"], data["atom_dict"]
    q_vecs = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 2.0, 1.5],
            [1.5, -2.5, 3.0],
            [3.0, 4.0, -5.0],
            [4.5, -5.5, 6.5],
        ]
    )

    f_mol_direct = form_factor(data["rho_mol"], np.zeros(3), grid, weights, q_vecs)
    f_mol_sum = np.zeros(len(q_vecs), dtype=complex)
    for atom in atom_dict.values():
        f_j = form_factor(atom["rho_hirshfeld"], atom["center"], grid, weights, q_vecs)
        f_mol_sum += f_j * np.exp(1j * (q_vecs @ atom["center"]))

    check_max(
        "Reconstruction |sum f_j*exp(i q.R_j) - F_mol|",
        float(np.abs(f_mol_sum - f_mol_direct).max()),
        1e-8,
    )


if __name__ == "__main__":
    tests = [
        (name, fn) for name, fn in list(globals().items()) if name.startswith("test_")
    ]
    failures = 0
    for name, fn in tests:
        print(f"\n{name}")
        try:
            fn()
        except AssertionError as err:
            failures += 1
            print(f"  -> ECHEC : {err}")
    print(
        f"\n{len(tests) - failures}/{len(tests)} tests réussis "
        f"(N_RADIAL={N_RADIAL}, Lebedev {LEBEDEV_ORDER})"
    )
    sys.exit(1 if failures else 0)
