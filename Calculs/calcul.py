import numpy as np
import sys
from pathlib import Path

atomes_dir = Path(__file__).resolve().parent.parent
if str(atomes_dir) not in sys.path:
    sys.path.append(str(atomes_dir))

from becke_grid.becke_grid import generate_grid, rm
from Calculs.poids import becke_weights

# Mêmes paramètres que main.py : les densités Multiwfn ont été calculées sur cette grille
n_rad = 19
lebedev_order = 53
lebedev_file = atomes_dir / "becke_grid" / f"lebedev_{lebedev_order}.txt"   # même fichier que generate_grid

def lebedev_weights(lebedev_file):
    """Poids angulaires de Lebedev, multipliés par 4π : leur somme vaut 4π (aire de la sphère unité)."""
    return np.loadtxt(lebedev_file)[:, 2] * 4 * np.pi


def chebyshev_weights(n_radial):
    """Gauss-Tchebychev (2e espèce, forme de Becke) : ∫_{-1}^{1} f(x) dx ≈ Σ w_i f(x_i).
    Retourne (x_i, w_i) ; la somme des w_i vaut ≈ 2 (longueur de [-1, 1])."""
    i = np.arange(1, n_radial + 1)
    theta_i = np.pi * i / (n_radial + 1)
    x_i = np.cos(theta_i)
    w_cheb = np.pi / (n_radial + 1) * np.sin(theta_i)
    return x_i, w_cheb


def radial_weights(n_radial, r_m):
    """Points et poids radiaux sur [0, ∞[ : ∫_0^∞ g(r) r² dr ≈ Σ w_i g(r_i).
    Changement de variable de Becke r = r_m (1+x)/(1-x) ; le facteur r² est inclus dans w_i."""
    x_i, w_cheb = chebyshev_weights(n_radial)
    r = r_m * (1 + x_i) / (1 - x_i)
    w_rad = w_cheb * (2 * r_m / (1 - x_i)**2) * r**2
    return r, w_rad


def total_weights(atom_dict, grid, n_radial, lebedev_file):
    """Poids W = w_Becke * w_rad * w_ang, un par point de `grid` (mêmes indices)."""
    w_leb = lebedev_weights(lebedev_file)         # somme = 4π
    n_ang = len(w_leb)
    n_pts = n_radial * n_ang

    centers = np.array([a['center'] for a in atom_dict.values()], dtype=float)
    Z = [int(a['Z']) for a in atom_dict.values()]
    assert len(grid) == len(atom_dict) * n_pts, "grid incohérente avec n_radial / Lebedev"

    w_becke = becke_weights(grid, centers, Z)     # (M, N)

    w_tot = np.empty(len(grid))
    for A, atom in enumerate(atom_dict.values()):
        _, w_rad = radial_weights(n_radial, rm[int(atom['Z'])])   # même r_m que dans generate_grid
        w_base = np.repeat(w_rad, n_ang) * np.tile(w_leb, n_radial)
        sl = slice(A * n_pts, (A + 1) * n_pts)    # points générés par l'atome A
        w_tot[sl] = w_becke[A, sl] * w_base       # poids de Becke de l'atome A seulement
    return w_tot


def form_factor(rho_j, center_j, grid, w_tot, q_vectors, chunk=32):
    """f_j(q) pour une liste de vecteurs q (K, 3) en bohr^-1. Retourne un array complexe (K,)."""
    rho_j = np.asarray(rho_j, dtype=float)
    if rho_j.shape != (len(grid),):
        raise ValueError(f"rho_j a {rho_j.shape} valeurs, la grille en a {len(grid)}")
    q_vectors = np.atleast_2d(np.asarray(q_vectors, dtype=float))

    rel = grid - np.asarray(center_j, dtype=float)    # r - R_j
    wr = w_tot * rho_j                                 # (N,)
    f = np.empty(len(q_vectors), dtype=complex)
    for s in range(0, len(q_vectors), chunk):          # par paquets : (N, chunk) en mémoire
        qs = q_vectors[s:s + chunk]
        f[s:s + chunk] = wr @ np.exp(1j * (rel @ qs.T))
    return f


def form_factor_spherical(rho_j, center_j, grid, w_tot, q_norms, dirs, w_dirs):
    """Moyenne sphérique : f(|q|) = Σ_k w_dirs[k] f(|q| u_k).
    dirs : (K, 3) directions unitaires, w_dirs : (K,) de somme 1 (ex. Lebedev, w/(4π))."""
    out = np.empty(len(q_norms), dtype=complex)
    for a, qn in enumerate(q_norms):
        out[a] = w_dirs @ form_factor(rho_j, center_j, grid, w_tot, qn * dirs)
    return out

if __name__ == "__main__":
    from extract_parameters.extract_centers_atoms import extract_centers_atoms
    from extract_parameters.extract_eletronic_densities import load_electronic_density

    data_dir = atomes_dir / "multiwfn_data"
    centers, atom_dict = extract_centers_atoms(data_dir / "urea.txt")
    for density_file in sorted((data_dir / "Isolated_Densities").glob("*.txt")):
        atom_dict = load_electronic_density(density_file, atom_dict)

    cart_array, grid = generate_grid(atom_dict, n_rad, lebedev_order)
    w_tot = total_weights(atom_dict, grid, n_rad, lebedev_file)

    q_vectors = np.array([[0, 0, q] for q in np.linspace(0, 4, 41)])    # q le long de z, en bohr^-1
    f = {}
    for num, atom in atom_dict.items():
        rho_j = atom['rho']                                  # densité atomique isolée (Multiwfn)
        f[num] = form_factor(rho_j, atom['center'], grid, w_tot, q_vectors)
        # Vérification : f(0) = nombre d'électrons de l'atome ≈ Z pour un atome neutre
        print(f"{atom['element']}{num} : Z = {atom['Z']:.0f}, f(0) = {f[num][0].real:.4f}, "
              f"f(q=4) = {f[num][-1].real:.4f}")
