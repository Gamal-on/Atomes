import numpy as np
from diffusion_factors.poids import becke_weights


def total_weights(
    cart_array: dict[int, np.ndarray],
    quadrature_weights: np.ndarray,
    centers: np.ndarray,
    radii: np.ndarray | None,
    n_iter: int,
) -> np.ndarray:
    """Poids d'integration W = w_quadrature x w_Becke de chaque point de la grille.

    cart_array, quadrature_weights : sorties de generate_grid.
    centers, radii : dans l'ordre des atomes de cart_array.
    n_iter : voir becke_weights.
    """
    points = np.concatenate(list(cart_array.values()))
    owner = np.repeat(np.arange(len(cart_array)), [len(p) for p in cart_array.values()])
    w_becke = becke_weights(points, centers, radii, n_iter)
    return quadrature_weights * w_becke[owner, np.arange(len(points))]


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


def form_factor_spherical(
    rho_j: np.ndarray,
    center_j: np.ndarray,
    points: np.ndarray,
    weights: np.ndarray,
    q_norms: np.ndarray,
    chunk: int = 16,
) -> np.ndarray:
    """f_j(|q|) moyenné sur les directions de q.

    f(q) = sum_k W_k rho_j(r_k) sin(q d_k)/(q d_k), avec d_k = |r_k - R_j| en bohr.
    q_norms en bohr^-1 ; retourne un array réel (N_q,).
    """
    distances = np.linalg.norm(points - center_j, axis=1)
    weighted_rho = weights * rho_j
    f = np.empty(len(q_norms))
    for start in range(0, len(q_norms), chunk):
        q = q_norms[start:start + chunk]
        f[start:start + chunk] = np.sinc(np.outer(q, distances) / np.pi) @ weighted_rho
    return f
