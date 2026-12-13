"""Vérification de tous les poids d'intégration de la grille.

Lancer :  python diffusion_factors/test_poids.py   (affiche chaque vérification avec sa valeur)
     ou :  pytest diffusion_factors/test_poids.py

Chaque test compare une intégrale calculée avec les poids à sa valeur exacte connue :
  1. Gauss-Tchebychev   : ∫_{-1}^{1} f(x) dx
  2. Poids radiaux      : ∫_0^∞ g(r) r² dr
  3. Lebedev            : ∫ f(direction) dΩ sur la sphère unité
  4. Becke              : partition de l'unité (Σ_A w_A = 1 en chaque point)
  5. Poids totaux       : ∫ ρ(r) d³r pour des densités gaussiennes de charge connue
"""

import sys
from math import factorial
from pathlib import Path

import numpy as np

atomes_dir = Path(__file__).resolve().parent.parent
if str(atomes_dir) not in sys.path:
    sys.path.append(str(atomes_dir))

from becke_grid.becke_grid import (
    generate_grid, gauss_chebyshev, radial_grid, lebedev,
)
from parameters.constants import ANGSTROM_TO_BOHR
from parameters.grid import (
    BECKE_N_ITER, BRAGG_SLATER_RADII_ANGSTROM, LEBEDEV_ORDER, N_RADIAL, R_M,
)
from diffusion_factors.poids import becke_weights
from diffusion_factors.calcul import total_weights
from extract_parameters.extract_centers_atoms import extract_centers_atoms



def check(nom, valeur, attendu, tol_rel):
    """Compare valeur et attendu (écart relatif, ou absolu si attendu = 0), affiche, puis assert."""
    ecart = abs(valeur - attendu) / (abs(attendu) if attendu != 0 else 1.0)
    ok = ecart <= tol_rel
    print(f"  [{'OK  ' if ok else 'FAUX'}] {nom:<48} = {valeur:.10g}   (attendu {attendu:.10g}, écart {ecart:.1e})")
    assert ok, f"{nom} : {valeur} au lieu de {attendu} (écart {ecart:.2e} > {tol_rel:.0e})"


def h2o():
    A = ANGSTROM_TO_BOHR
    return {
        1: {'element': 'O', 'Z': 8.0, 'center': np.array([0.0,  0.000, 0.000]) * A},
        2: {'element': 'H', 'Z': 1.0, 'center': np.array([0.0,  0.757, 0.587]) * A},
        3: {'element': 'H', 'Z': 1.0, 'center': np.array([0.0, -0.757, 0.587]) * A},
    }


def uree():
    _, atom_dict = extract_centers_atoms(atomes_dir / "multiwfn_data" / "urea.txt")
    return atom_dict


# ---------------------------------------------------------------- 1. Gauss-Tchebychev

def test_chebyshev():
    for n in (19, 50):
        x, w = gauss_chebyshev(n)
        # ∫ 1 dx et ∫ x² dx ne sont pas exacts (1 n'est pas de la forme √(1-x²) × polynôme) :
        # l'erreur diminue quand n augmente (≈ 2e-3 pour n = 19)
        check(f"n={n}  Σ w_i  (= ∫ 1 dx)", w.sum(), 2.0, 1e-2)
        check(f"n={n}  ∫ x² dx", w @ x**2, 2 / 3, 1e-2)
        check(f"n={n}  ∫ x dx", w @ x, 0.0, 1e-12)
        # La règle est exacte pour f(x) = √(1-x²) × polynôme : ici ∫ √(1-x²) dx = π/2
        check(f"n={n}  ∫ √(1-x²) dx", w @ np.sqrt(1 - x**2), np.pi / 2, 1e-12)


# ---------------------------------------------------------------- 2. Poids radiaux

def test_radial():
    for el in R_M:
        for n in (N_RADIAL[el], 50):
            r, w = radial_grid(n, R_M[el])
            assert np.all(w > 0) and np.all(np.diff(r) < 0), "poids radiaux négatifs ou rayons non ordonnés"
            # ∫_0^∞ r^k e^{-r} r² dr = (k+2)!
            for k in (0, 2):
                check(f"{el} n={n}  ∫ r^{k} e^(-r) r² dr", w @ (r**k * np.exp(-r)), factorial(k + 2), 1e-2)
            # ∫_0^∞ e^{-r²} r² dr = √π / 4
            check(f"{el} n={n}  ∫ e^(-r²) r² dr", w @ np.exp(-r**2), np.sqrt(np.pi) / 4, 1e-2)


# ---------------------------------------------------------------- 3. Lebedev

def test_lebedev():
    u, w = lebedev(LEBEDEV_ORDER)
    x, y, z = u.T
    assert len(w) == len(u)
    check("Σ w  (= aire de la sphère 4π)", w.sum(), 4 * np.pi, 1e-10)
    check("∫ x dΩ", w @ x, 0.0, 1e-10)
    check("∫ x² dΩ", w @ x**2, 4 * np.pi / 3, 1e-10)
    check("∫ z² dΩ", w @ z**2, 4 * np.pi / 3, 1e-10)
    check("∫ x² y² dΩ", w @ (x**2 * y**2), 4 * np.pi / 15, 1e-10)
    check("∫ x⁴ dΩ", w @ x**4, 4 * np.pi / 5, 1e-10)


# ---------------------------------------------------------------- 4. Becke

def verifie_becke(nom, atom_dict):
    _, grid, _ = generate_grid(atom_dict, R_M, N_RADIAL, LEBEDEV_ORDER)
    centers = np.array([a['center'] for a in atom_dict.values()], dtype=float)
    radii = np.array([BRAGG_SLATER_RADII_ANGSTROM[a['element']] for a in atom_dict.values()])

    w = becke_weights(grid, centers, radii, BECKE_N_ITER)          # (M, N)
    check(f"{nom}  max |Σ_A w_A - 1|", np.abs(w.sum(axis=0) - 1).max(), 0.0, 1e-12)
    check(f"{nom}  min des w_A (doit être ≥ 0)", min(w.min(), 0.0), 0.0, 1e-12)
    check(f"{nom}  max des w_A (doit être ≤ 1)", max(w.max(), 1.0), 1.0, 1e-12)

    # Sur chaque noyau, le poids de l'atome lui-même vaut 1
    w_noyaux = becke_weights(centers, centers, radii, BECKE_N_ITER)  # (M, M)
    check(f"{nom}  min_A w_A(noyau A)", w_noyaux.diagonal().min(), 1.0, 1e-12)


def test_becke_h2o():
    verifie_becke("H2O", h2o())


def test_becke_uree():
    verifie_becke("urée", uree())


# ---------------------------------------------------------------- 5. Poids totaux

def verifie_total(nom, atom_dict):
    cart_array, grid, quadrature_weights = generate_grid(atom_dict, R_M, N_RADIAL, LEBEDEV_ORDER)
    centers = np.array([a['center'] for a in atom_dict.values()], dtype=float)
    radii = np.array([BRAGG_SLATER_RADII_ANGSTROM[a['element']] for a in atom_dict.values()])
    W = total_weights(cart_array, quadrature_weights, centers, radii, BECKE_N_ITER)
    assert W.shape == (len(grid),) and np.all(W >= 0)

    # Une gaussienne normalisée (charge 1) sur chaque atome : chacune doit s'intégrer à 1
    alpha = 1.0
    for num, atom in atom_dict.items():
        r2 = np.sum((grid - atom['center'])**2, axis=1)
        rho = (alpha / np.pi)**1.5 * np.exp(-alpha * r2)
        check(f"{nom}  ∫ gaussienne sur {atom['element']}{num}", W @ rho, 1.0, 2e-3)

    # Densité totale : Z_A électrons sur chaque atome, gaussiennes plus serrées sur les atomes lourds
    rho = np.zeros(len(grid))
    for atom in atom_dict.values():
        a = atom['Z']**1.5 / 2
        rho += atom['Z'] * (a / np.pi)**1.5 * np.exp(-a * np.sum((grid - atom['center'])**2, axis=1))
    n_elec = sum(a['Z'] for a in atom_dict.values())
    check(f"{nom}  ∫ ρ (nombre d'électrons)", W @ rho, n_elec, 2e-3)


def test_total_h2o():
    verifie_total("H2O", h2o())


def test_total_uree():
    verifie_total("urée", uree())


if __name__ == "__main__":
    tests = [(nom, f) for nom, f in list(globals().items()) if nom.startswith("test_")]
    echecs = 0
    for nom, f in tests:
        print(f"\n{nom}")
        try:
            f()
        except AssertionError as e:
            echecs += 1
            print(f"  -> ÉCHEC : {e}")
    print(f"\n{len(tests) - echecs}/{len(tests)} tests réussis (points radiaux {N_RADIAL}, Lebedev {LEBEDEV_ORDER})")
    sys.exit(1 if echecs else 0)
