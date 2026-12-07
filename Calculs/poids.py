import numpy as np
from becke_grid.becke_grid import BRAGG_RADII


def p(nu):
    return 1.5 * nu - 0.5 * nu**3


def becke_weights(points, centers, Z, k=3, adjust=True):
    """Retourne w de forme (M, N) : w[A, n] = poids de l'atome A au point n."""
    M = len(centers)

    d = np.linalg.norm(points[None, :, :] - centers[:, None, :], axis=2)

    R = np.linalg.norm(centers[:, None, :] - centers[None, :, :], axis=2)
    np.fill_diagonal(R, 1.0)

    mu = (d[:, None, :] - d[None, :, :]) / R[:, :, None]

    if adjust:
        rad = np.array([BRAGG_RADII[z] for z in Z])
        chi = rad[:, None] / rad[None, :]
        u = (chi - 1) / (chi + 1)
        a = np.clip(u / (u**2 - 1), -0.5, 0.5)
        nu = mu + a[:, :, None] * (1 - mu**2)
    else:
        nu = mu

    for _ in range(k):
        nu = p(nu)

    s = 0.5 * (1 - nu)
    idx = np.arange(M)
    s[idx, idx, :] = 1.0

    P = s.prod(axis=1)
    return P / P.sum(axis=0)