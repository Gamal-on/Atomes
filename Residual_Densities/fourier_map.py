"""Step 6 — 3D residual electron density Fourier synthesis :math:`\\Delta\\rho(x, y, z)`.

Reusable, import-safe implementation of the periodic 3D Fourier synthesis from
``Residual_Densities/Calcul 3D Grid.py`` so Step 6 can be unit-tested and
connected directly to ``Structure_Factors``.
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence

import numpy as np


def reciprocal_basis(
    a: float,
    b: float,
    c: float,
    alpha_deg: float = 90.0,
    beta_deg: float = 90.0,
    gamma_deg: float = 90.0,
) -> tuple[float, np.ndarray, np.ndarray, np.ndarray]:
    """Return ``(volume, b1, b2, b3)`` in crystallographic reciprocal units (:math:`\\AA^{-1}`)."""
    alpha = math.radians(alpha_deg)
    beta = math.radians(beta_deg)
    gamma = math.radians(gamma_deg)

    v_red = math.sqrt(
        1.0
        - math.cos(alpha) ** 2
        - math.cos(beta) ** 2
        - math.cos(gamma) ** 2
        + 2.0 * math.cos(alpha) * math.cos(beta) * math.cos(gamma)
    )
    volume = a * b * c * v_red

    sin_g = math.sin(gamma)
    b1 = np.array(
        [
            1.0 / a,
            -math.cos(gamma) / (a * sin_g),
            (math.cos(gamma) * math.cos(alpha) - math.cos(beta)) / (a * v_red * sin_g),
        ],
        dtype=float,
    )
    b2 = np.array(
        [
            0.0,
            1.0 / (b * sin_g),
            (math.cos(gamma) * math.cos(beta) - math.cos(alpha)) / (b * v_red * sin_g),
        ],
        dtype=float,
    )
    b3 = np.array([0.0, 0.0, sin_g / (c * v_red)], dtype=float)
    return volume, b1, b2, b3


def nb_points_periodique(
    longueur: float,
    indice_max: int,
    pas_cible: float = 0.10,
) -> int:
    """Return an even grid count satisfying ``longueur / N <= pas_cible`` and Shannon's limit."""
    pas_max = pas_cible
    if indice_max > 0:
        pas_shannon = longueur / (2.0 * indice_max)
        pas_max = min(pas_cible, 0.99 * pas_shannon)
    n = max(2, int(math.ceil(longueur / pas_max)))
    if n % 2 != 0:
        n += 1
    return n


def compute_residual_density_3d(
    delta_f: Mapping[tuple[int, int, int], complex],
    cell_abc: tuple[float, float, float] = (5.578, 5.578, 4.686),
    cell_angles_deg: tuple[float, float, float] = (90.0, 90.0, 90.0),
    pas_cible: float = 0.10,
    fourier_sign: int = +1,
    apply_friedel_completion: bool = True,
    exclude_origin: bool = True,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Synthesize a periodic 3D residual density map :math:`\\Delta\\rho(x, y, z)` (in :math:`e/\\AA^3`).

    .. math::
        \\Delta\\rho(\\mathbf{r}) = \\frac{1}{V} \\sum_{\\mathbf{h} \\neq \\mathbf{0}}
            w_{\\text{Friedel}}(\\mathbf{h})\\,\\Delta F(\\mathbf{h})\\,
            \\exp\\!\\left(\\text{sign}\\cdot 2\\pi i\\,\\mathbf{G}_{\\mathbf{h}}\\cdot\\mathbf{r}\\right)

    Parameters
    ----------
    delta_f : mapping
        ``{(h, k, l): complex}`` structure-factor differences.
    cell_abc : (a, b, c) in Angstrom.
    cell_angles_deg : (alpha, beta, gamma) in degrees.
    pas_cible : float
        Target grid spacing in Angstrom.
    fourier_sign : {+1, -1}
        ``+1`` when ``delta_f`` uses CRYSTAL14's :math:`e^{-2\\pi i\\mathbf{h}\\cdot\\mathbf{r}}`
        convention; ``-1`` when ``delta_f`` uses IUCr/NoSpherA2's :math:`e^{+2\\pi i\\mathbf{h}\\cdot\\mathbf{r}}`.
    apply_friedel_completion : bool
        If ``True``, doubles reflections whose Friedel mate ``(-h, -k, -l)`` is
        absent from ``delta_f`` (valid because taking ``np.real(...)`` automatically
        adds the complex-conjugate partner).

    Returns
    -------
    X, Y, Z, values : four ``(Nx, Ny, Nz)`` ndarrays
        Cartesian coordinates (Å) and real residual density :math:`\\Delta\\rho` (:math:`e/\\AA^3`).
    """
    keys = set(delta_f.keys())
    if exclude_origin:
        keys.discard((0, 0, 0))
    if not keys:
        msg = "delta_f contains no non-zero reflections."
        raise ValueError(msg)

    a, b, c = cell_abc
    volume, b1, b2, b3 = reciprocal_basis(a, b, c, *cell_angles_deg)

    f_list: list[complex] = []
    gx_list: list[float] = []
    gy_list: list[float] = []
    gz_list: list[float] = []

    for h, k, l in sorted(keys):
        weight = (
            2.0
            if (apply_friedel_completion and (-h, -k, -l) not in keys)
            else 1.0
        )
        f_list.append(weight * complex(delta_f[(h, k, l)]))
        gx_list.append(h * b1[0] + k * b2[0] + l * b3[0])
        gy_list.append(h * b1[1] + k * b2[1] + l * b3[1])
        gz_list.append(h * b1[2] + k * b2[2] + l * b3[2])

    f_arr = np.asarray(f_list, dtype=np.complex128)
    gx_arr = np.asarray(gx_list, dtype=float)
    gy_arr = np.asarray(gy_list, dtype=float)
    gz_arr = np.asarray(gz_list, dtype=float)

    hmax = max(abs(h) for h, _, _ in keys)
    kmax = max(abs(k) for _, k, _ in keys)
    lmax = max(abs(l) for _, _, l in keys)

    nx = nb_points_periodique(a, hmax, pas_cible)
    ny = nb_points_periodique(b, kmax, pas_cible)
    nz = nb_points_periodique(c, lmax, pas_cible)

    x_vals = np.linspace(0.0, a, nx, endpoint=False)
    y_vals = np.linspace(0.0, b, ny, endpoint=False)
    z_vals = np.linspace(0.0, c, nz, endpoint=False)
    x_grid, y_grid, z_grid = np.meshgrid(x_vals, y_vals, z_vals, indexing="ij")

    ex = np.exp((fourier_sign * 2j * math.pi) * np.outer(x_vals, gx_arr))
    ey = np.exp((fourier_sign * 2j * math.pi) * np.outer(y_vals, gy_arr))
    ez = np.exp((fourier_sign * 2j * math.pi) * np.outer(z_vals, gz_arr))

    grid_complex = np.empty((nx, ny, nz), dtype=np.complex128)
    for iz in range(nz):
        grid_complex[:, :, iz] = ex @ (ey * (f_arr * ez[iz])).T

    values = np.real(grid_complex) / volume
    return x_grid, y_grid, z_grid, values


def expand_reflections_by_symmetry(
    f_dict: Mapping[tuple[int, int, int], complex],
    symops: Sequence[tuple[np.ndarray, np.ndarray]],
    phase_sign: int = -1,
    include_friedel: bool = True,
) -> dict[tuple[int, int, int], complex]:
    """Expand a unique-octant reflection dictionary to the full 3D reciprocal sphere.

    For space-group operation :math:`(R_g, \\mathbf{t}_g)`:
    - In CRYSTAL14 convention (``phase_sign=-1``, :math:`e^{-2\\pi i\\mathbf{h}\\cdot\\mathbf{r}}`):
      :math:`F(R_g^T \\mathbf{h}) = F(\\mathbf{h})\\,e^{+2\\pi i\\,\\mathbf{h}\\cdot\\mathbf{t}_g}`.
    - In IUCr / NoSpherA2 convention (``phase_sign=+1``, :math:`e^{+2\\pi i\\mathbf{h}\\cdot\\mathbf{r}}`):
      :math:`F(R_g^T \\mathbf{h}) = F(\\mathbf{h})\\,e^{-2\\pi i\\,\\mathbf{h}\\cdot\\mathbf{t}_g}`.

    If multiple input reflections map onto the same ``(h', k', l')``, their
    complex values are averaged.
    """
    accum: dict[tuple[int, int, int], list[complex]] = {}
    for hkl, val in f_dict.items():
        h_vec = np.asarray(hkl, dtype=float)
        f_val = complex(val)
        for rot, trans in symops:
            h_rot = tuple(int(round(x)) for x in (rot.T @ h_vec))
            shift = np.exp((-phase_sign * 2j * math.pi) * float(np.dot(h_vec, trans)))
            f_rot = f_val * shift
            accum.setdefault(h_rot, []).append(f_rot)
            if include_friedel:
                h_neg = (-h_rot[0], -h_rot[1], -h_rot[2])
                accum.setdefault(h_neg, []).append(f_rot.conjugate())
    return {hkl: complex(np.mean(vals)) for hkl, vals in accum.items()}


def build_delta_f_from_crystal_dicts(
    fs_stat: Mapping[tuple[int, int, int], Sequence[float]],
    fs_dyn: Mapping[tuple[int, int, int], Sequence[float]],
) -> dict[tuple[int, int, int], complex]:
    """Build ``(|F_stat| - |F_dyn|) * exp(i * phi_dyn)`` matching ``Calcul 3D Grid.py``."""
    common = (set(fs_stat.keys()) & set(fs_dyn.keys())) - {(0, 0, 0)}
    result: dict[tuple[int, int, int], complex] = {}
    for hkl in common:
        amp_stat = math.hypot(fs_stat[hkl][0], fs_stat[hkl][1])
        amp_dyn = math.hypot(fs_dyn[hkl][0], fs_dyn[hkl][1])
        phi = float(fs_dyn[hkl][2])
        result[hkl] = (amp_stat - amp_dyn) * complex(math.cos(phi), math.sin(phi))
    return result
