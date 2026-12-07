"""Quadrature weights (radial Gauss-Chebyshev x angular Lebedev x Becke).

Compatible with ``Grid/becke_grid.py`` from ``dev1`` (element-dependent
Bragg-Slater radii ``rm[Z]`` and optional Becke hetero-atomic size adjustment).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from Grid.becke_grid import BRAGG_RADII, rm


def p(nu: np.ndarray) -> np.ndarray:
    """Becke smoothing polynomial p(mu) = 3/2 mu - 1/2 mu^3."""
    return 1.5 * nu - 0.5 * (nu**3)


def becke_weights(
    points: np.ndarray,
    centers: np.ndarray,
    Z: list[int] | np.ndarray,
    k: int = 3,
    adjust: bool = True,
) -> np.ndarray:
    """Retourne w de forme (M, N) : w[A, n] = poids de Becke de l'atome A au point n."""
    pts = np.asarray(points, dtype=float)
    ctrs = np.asarray(centers, dtype=float)
    z_arr = [int(z) for z in Z]
    m_atoms = len(ctrs)
    n_pts = len(pts)

    if m_atoms == 1:
        return np.ones((1, n_pts), dtype=float)

    # d[A, n] : distance du point n à l'atome A
    d = np.linalg.norm(pts[None, :, :] - ctrs[:, None, :], axis=2)

    # R[A, B] : distance entre atomes
    r_mat = np.linalg.norm(ctrs[:, None, :] - ctrs[None, :, :], axis=2)
    np.fill_diagonal(r_mat, 1.0)  # évite la division par 0

    # mu[A, B, n] = (d_A - d_B) / R_AB
    mu = (d[:, None, :] - d[None, :, :]) / r_mat[:, :, None]

    if adjust:  # ajustement de taille de Becke (Bragg-Slater)
        rad = np.array([BRAGG_RADII[z] for z in z_arr], dtype=float)
        chi = rad[:, None] / rad[None, :]
        u = (chi - 1.0) / (chi + 1.0)
        with np.errstate(divide="ignore", invalid="ignore"):
            a = np.where(np.isclose(u**2, 1.0), 0.0, u / (u**2 - 1.0))
        a = np.clip(a, -0.5, 0.5)
        nu = mu + a[:, :, None] * (1.0 - mu**2)
    else:
        nu = mu

    for _ in range(k):  # f_k = p(p(p(nu)))
        nu = p(nu)

    s = 0.5 * (1.0 - nu)
    idx = np.arange(m_atoms)
    s[idx, idx, :] = 1.0  # on exclut j = i du produit

    p_prod = s.prod(axis=1)  # (M, N) : produit sur j
    return p_prod / p_prod.sum(axis=0)  # normalisation : somme sur A = 1


def compute_grid_weights(
    atom_dict: dict[int, dict],
    grid: np.ndarray,
    n_radial: int,
    lebedev_order: int,
    k: int = 3,
    adjust: bool = True,
) -> np.ndarray:
    """Compute combined integration weights ``w_rad * w_leb * w_becke`` for ``Grid.becke_grid.generate_grid``.

    Parameters
    ----------
    atom_dict : dict
        ``{atom_num: {'Z': float, 'center': (3,) array in bohr, ...}}`` in the
        exact insertion order used by ``generate_grid``.
    grid : (N_points, 3) ndarray
        Stacked grid returned by ``Grid.becke_grid.generate_grid``.
    n_radial : int
        Number of Gauss-Chebyshev radial shells per atom.
    lebedev_order : int
        Lebedev angular grid order (e.g. 7, 15, 29, 53, 101).
    k : int
        Number of Becke polynomial smoothing iterations (default 3).
    adjust : bool
        Apply Becke Bragg-Slater hetero-atomic size adjustment (default True).

    Returns
    -------
    weights : (N_points,) ndarray
        Quadrature weights in Bohr^3 aligned with ``grid``.
    """
    lebedev_path = Path(__file__).parent / f"lebedev_{lebedev_order}.txt"
    if not lebedev_path.exists():
        raise FileNotFoundError(f"Le fichier {lebedev_path.name} est introuvable.")
    lebedev_data = np.loadtxt(lebedev_path)
    w_leb = lebedev_data[:, 2] * 4.0 * np.pi
    n_ang = len(w_leb)
    n_per_atom = n_radial * n_ang

    # Gauss-Chebyshev (second kind) radial weights for mapping r = r_m * (1+x)/(1-x)
    indices = np.arange(1, n_radial + 1)
    x_i = np.cos(np.pi * indices / (n_radial + 1))
    w_x_cheby = (np.pi / (n_radial + 1)) * np.sin(np.pi * indices / (n_radial + 1))

    atoms_ordered = list(atom_dict.values())
    centers = np.array([np.asarray(a["center"], dtype=float) for a in atoms_ordered])
    z_list = [int(a["Z"]) for a in atoms_ordered]

    # Compute Becke weights in chunks per atomic grid to keep memory low
    weights = np.empty(len(grid), dtype=float)
    w_ang_total = np.tile(w_leb, n_radial)

    for idx_atom, z_val in enumerate(z_list):
        r_m_val = rm[z_val]
        r_i = r_m_val * (1.0 + x_i) / (1.0 - x_i)
        jacobien = (2.0 * r_m_val) / ((1.0 - x_i) ** 2)
        w_rad = w_x_cheby * jacobien * (r_i**2)
        w_base = np.repeat(w_rad, n_ang) * w_ang_total

        start = idx_atom * n_per_atom
        stop = start + n_per_atom
        w_becke_block = becke_weights(
            grid[start:stop], centers, z_list, k=k, adjust=adjust
        )[idx_atom]
        weights[start:stop] = w_base * w_becke_block

    return weights


if __name__ == "__main__":
    ordre_choisi = 29
    lebedev_data = np.loadtxt(Path(__file__).parent / f"lebedev_{ordre_choisi}.txt")
    w_leb = lebedev_data[:, 2] * 4 * np.pi
    print(w_leb[:10])
    print("Somme w_leb / (4*pi) =", sum(w_leb) / (4 * np.pi))
    print("Nombre de points angulaires =", len(w_leb))
