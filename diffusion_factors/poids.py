import numpy as np


def p(nu: np.ndarray) -> np.ndarray:
    """Polynôme de Becke (éq. 19)."""
    return 1.5 * nu - 0.5 * nu**3


def size_adjustment(radii: np.ndarray) -> np.ndarray:
    """Paramètres a_ij de décalage des frontières entre atomes (Annexe, A3-A6)."""
    chi = radii[:, None] / radii[None, :]
    u = (chi - 1) / (chi + 1)
    return np.clip(u / (u**2 - 1), -0.5, 0.5)


def becke_weights(
    points: np.ndarray,
    centers: np.ndarray,
    radii: np.ndarray | None,
    n_iter: int,
    chunk: int | None = None,
) -> np.ndarray:
    """Poids de Becke w[A, n] de l'atome A au point n, de forme (M, N).

    radii : rayons des atomes pour décaler les frontières ; None : plans médiateurs.
    n_iter : nombre d'itérations k du polynôme p (éq. 20).
    chunk : nombre de points traités à la fois, pour limiter la mémoire.
    """
    points = np.asarray(points, dtype=float)
    centers = np.asarray(centers, dtype=float)
    M, N = len(centers), len(points)

    R = np.linalg.norm(centers[:, None, :] - centers[None, :, :], axis=2)
    np.fill_diagonal(R, 1.0)
    a = np.zeros((M, M)) if radii is None else size_adjustment(np.asarray(radii))

    chunk = chunk or max(N, 1)
    idx = np.arange(M)
    w = np.empty((M, N))
    for start in range(0, N, chunk):
        pts = points[start:start + chunk]
        d = np.linalg.norm(pts[None, :, :] - centers[:, None, :], axis=2)
        mu = (d[:, None, :] - d[None, :, :]) / R[:, :, None]
        nu = mu + a[:, :, None] * (1 - mu**2)
        for _ in range(n_iter):
            nu = p(nu)
        s = 0.5 * (1 - nu)
        s[idx, idx, :] = 1.0
        P = s.prod(axis=1)
        w[:, start:start + chunk] = P / P.sum(axis=0)

    return w
