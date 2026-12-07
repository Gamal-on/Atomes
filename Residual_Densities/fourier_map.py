"""Step 6 — 3D electron density and residual density synthesis :math:`\\Delta\\rho(x, y, z)`.

Supports both:
- **Periodic / multi-cell / arbitrary-box Fourier synthesis** from structure factors
  (integer Bragg reflections as well as non-integer/satellite vectors).
- **Direct real-space residual density comparison** :math:`\\Delta\\rho(\\mathbf{r}) = \\rho_{\\text{exp}}(\\mathbf{r}) - \\rho_{\\text{calc}}(\\mathbf{r})`
  on arbitrary non-periodic 3D grids, point clouds, or Gaussian ``.cube`` files.
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from pathlib import Path

import numpy as np

BOHR_TO_ANGSTROM = 0.529177210903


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
    indice_max: float,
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


def _prepare_fourier_terms(
    f_dict: Mapping[tuple[float, float, float], complex],
    cell_abc: tuple[float, float, float],
    cell_angles_deg: tuple[float, float, float],
    apply_friedel_completion: bool,
    exclude_origin: bool,
) -> tuple[float, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Build ``(volume, F_arr, Gx, Gy, Gz)`` arrays from a reflection mapping."""
    keys = set(f_dict.keys())
    if exclude_origin:
        keys.discard((0, 0, 0))
        keys.discard((0.0, 0.0, 0.0))
    if not keys:
        msg = "Reflection dictionary contains no usable reflections."
        raise ValueError(msg)

    a, b, c = cell_abc
    volume, b1, b2, b3 = reciprocal_basis(a, b, c, *cell_angles_deg)

    f_list: list[complex] = []
    gx_list: list[float] = []
    gy_list: list[float] = []
    gz_list: list[float] = []

    for hkl in sorted(keys):
        h, k, l = hkl
        is_origin = (h == 0 and k == 0 and l == 0)
        if apply_friedel_completion and not is_origin and (-h, -k, -l) not in keys:
            weight = 2.0
        else:
            weight = 1.0
        f_list.append(weight * complex(f_dict[hkl]))
        gx_list.append(h * b1[0] + k * b2[0] + l * b3[0])
        gy_list.append(h * b1[1] + k * b2[1] + l * b3[1])
        gz_list.append(h * b1[2] + k * b2[2] + l * b3[2])

    return (
        volume,
        np.asarray(f_list, dtype=np.complex128),
        np.asarray(gx_list, dtype=float),
        np.asarray(gy_list, dtype=float),
        np.asarray(gz_list, dtype=float),
    )


def compute_residual_density_3d(
    delta_f: Mapping[tuple[float, float, float], complex],
    cell_abc: tuple[float, float, float] = (5.578, 5.578, 4.686),
    cell_angles_deg: tuple[float, float, float] = (90.0, 90.0, 90.0),
    pas_cible: float = 0.10,
    fourier_sign: int = +1,
    apply_friedel_completion: bool = True,
    exclude_origin: bool = True,
    n_cells: tuple[int, int, int] = (1, 1, 1),
    bounds: tuple[tuple[float, float], tuple[float, float], tuple[float, float]]
    | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Synthesize a 3D density or residual density map :math:`\\Delta\\rho(x, y, z)` (in :math:`e/\\AA^3`).

    .. math::
        \\Delta\\rho(\\mathbf{r}) = \\frac{1}{V} \\sum_{\\mathbf{h}}
            w_{\\text{Friedel}}(\\mathbf{h})\\,\\Delta F(\\mathbf{h})\\,
            \\exp\\!\\left(\\text{sign}\\cdot 2\\pi i\\,\\mathbf{G}_{\\mathbf{h}}\\cdot\\mathbf{r}\\right)

    Parameters
    ----------
    delta_f : mapping
        ``{(h, k, l): complex}`` structure factors or differences (supports
        integer Bragg indices as well as non-integer/incommensurate vectors).
    cell_abc : (a, b, c) in Angstrom.
    cell_angles_deg : (alpha, beta, gamma) in degrees.
    pas_cible : float
        Target grid spacing in Angstrom.
    fourier_sign : {+1, -1}
        ``+1`` when ``delta_f`` uses CRYSTAL14's :math:`e^{-2\\pi i\\mathbf{h}\\cdot\\mathbf{r}}`
        convention; ``-1`` when ``delta_f`` uses IUCr/NoSpherA2's :math:`e^{+2\\pi i\\mathbf{h}\\cdot\\mathbf{r}}`.
    apply_friedel_completion : bool
        If ``True``, doubles non-origin reflections whose Friedel mate
        ``(-h, -k, -l)`` is absent from ``delta_f``.
    exclude_origin : bool
        If ``True`` (default for residual maps), drops ``(0, 0, 0)``. Set
        ``False`` when synthesizing a total electron density :math:`\\rho(\\mathbf{r})`.
    n_cells : (nx_cells, ny_cells, nz_cells)
        Number of unit cells along ``(a, b, c)`` when ``bounds`` is ``None``.
        Default ``(1, 1, 1)`` evaluates on ``[0, a) x [0, b) x [0, c)``; e.g.
        ``(2, 2, 2)`` covers ``[0, 2a) x [0, 2b) x [0, 2c)``.
    bounds : ((xmin, xmax), (ymin, ymax), (zmin, zmax)), optional
        Explicit 3D Cartesian box in Angstrom (overrides ``n_cells``). Useful
        for arbitrary non-periodic regions, custom slabs, or supercells.

    Returns
    -------
    X, Y, Z, values : four ``(Nx, Ny, Nz)`` ndarrays
        Cartesian coordinates (Å) and real density :math:`\\Delta\\rho` (:math:`e/\\AA^3`).
    """
    volume, f_arr, gx_arr, gy_arr, gz_arr = _prepare_fourier_terms(
        delta_f, cell_abc, cell_angles_deg, apply_friedel_completion, exclude_origin
    )
    a, b, c = cell_abc

    active_keys = [
        k for k in delta_f if not (exclude_origin and k[0] == 0 and k[1] == 0 and k[2] == 0)
    ]
    hmax = max(abs(h) for h, _, _ in active_keys)
    kmax = max(abs(k) for _, k, _ in active_keys)
    lmax = max(abs(l) for _, _, l in active_keys)

    if bounds is not None:
        (xmin, xmax), (ymin, ymax), (zmin, zmax) = bounds
        lx, ly, lz = xmax - xmin, ymax - ymin, zmax - zmin
        if lx <= 0 or ly <= 0 or lz <= 0:
            msg = f"All box dimensions must be strictly positive, got {bounds}."
            raise ValueError(msg)
        nx = max(2, int(math.ceil(lx / pas_cible)) + 1)
        ny = max(2, int(math.ceil(ly / pas_cible)) + 1)
        nz = max(2, int(math.ceil(lz / pas_cible)) + 1)
        x_vals = np.linspace(xmin, xmax, nx, endpoint=True)
        y_vals = np.linspace(ymin, ymax, ny, endpoint=True)
        z_vals = np.linspace(zmin, zmax, nz, endpoint=True)
    else:
        nc_x, nc_y, nc_z = (int(n_cells[0]), int(n_cells[1]), int(n_cells[2]))
        if nc_x < 1 or nc_y < 1 or nc_z < 1:
            msg = f"n_cells entries must be >= 1, got {n_cells}."
            raise ValueError(msg)
        nx = nc_x * nb_points_periodique(a, hmax, pas_cible)
        ny = nc_y * nb_points_periodique(b, kmax, pas_cible)
        nz = nc_z * nb_points_periodique(c, lmax, pas_cible)
        x_vals = np.linspace(0.0, nc_x * a, nx, endpoint=False)
        y_vals = np.linspace(0.0, nc_y * b, ny, endpoint=False)
        z_vals = np.linspace(0.0, nc_z * c, nz, endpoint=False)

    x_grid, y_grid, z_grid = np.meshgrid(x_vals, y_vals, z_vals, indexing="ij")

    ex = np.exp((fourier_sign * 2j * math.pi) * np.outer(x_vals, gx_arr))
    ey = np.exp((fourier_sign * 2j * math.pi) * np.outer(y_vals, gy_arr))
    ez = np.exp((fourier_sign * 2j * math.pi) * np.outer(z_vals, gz_arr))

    grid_complex = np.empty((nx, ny, nz), dtype=np.complex128)
    for iz in range(nz):
        grid_complex[:, :, iz] = ex @ (ey * (f_arr * ez[iz])).T

    values = np.real(grid_complex) / volume
    return x_grid, y_grid, z_grid, values


def evaluate_fourier_density_at_points(
    f_dict: Mapping[tuple[float, float, float], complex],
    points_ang: np.ndarray,
    cell_abc: tuple[float, float, float] = (5.578, 5.578, 4.686),
    cell_angles_deg: tuple[float, float, float] = (90.0, 90.0, 90.0),
    fourier_sign: int = +1,
    apply_friedel_completion: bool = True,
    exclude_origin: bool = False,
    chunk_size: int = 20000,
) -> np.ndarray:
    """Evaluate a Fourier electron density :math:`\\rho(\\mathbf{r})` at arbitrary 3D points (in Å).

    Useful when comparing against a non-periodic experimental density
    :math:`\\rho_{\\text{exp}}(\\mathbf{r})` defined on arbitrary coordinates or a
    ``.cube`` volume. Keeps ``(0, 0, 0)`` by default so total electron density
    is preserved.
    """
    pts = np.asarray(points_ang, dtype=float)
    orig_shape = pts.shape[:-1]
    pts_flat = pts.reshape(-1, 3)

    volume, f_arr, gx_arr, gy_arr, gz_arr = _prepare_fourier_terms(
        f_dict, cell_abc, cell_angles_deg, apply_friedel_completion, exclude_origin
    )
    g_mat = np.column_stack([gx_arr, gy_arr, gz_arr])  # (M_refl, 3)

    out = np.empty(pts_flat.shape[0], dtype=float)
    for start in range(0, pts_flat.shape[0], chunk_size):
        stop = min(start + chunk_size, pts_flat.shape[0])
        phase = (fourier_sign * 2j * math.pi) * (pts_flat[start:stop] @ g_mat.T)
        out[start:stop] = np.real(np.exp(phase) @ f_arr) / volume

    return out.reshape(orig_shape)


def compute_residual_from_density_grid(
    rho_exp: np.ndarray,
    points_ang: np.ndarray | None = None,
    rho_calc: np.ndarray | None = None,
    f_calc: Mapping[tuple[float, float, float], complex] | None = None,
    cell_abc: tuple[float, float, float] = (5.578, 5.578, 4.686),
    cell_angles_deg: tuple[float, float, float] = (90.0, 90.0, 90.0),
    fourier_sign: int = +1,
    apply_friedel_completion: bool = True,
    exclude_origin: bool = False,
    fit_scale: bool = False,
) -> tuple[np.ndarray, dict[str, float]]:
    """Compute real-space residual density :math:`\\Delta\\rho = \\rho_{\\text{exp}}/k - \\rho_{\\text{calc}}` on any grid.

    Works for **non-periodic** experimental density inputs (e.g. a 3D volume,
    ``.cube`` file, supercell, or irregular point cloud) without assuming
    single-unit-cell periodicity.

    Provide either:
    - ``rho_calc``: model density already evaluated at the same points as ``rho_exp``, OR
    - ``f_calc`` + ``points_ang``: structure factors synthesized directly at ``points_ang``.
    """
    exp_arr = np.asarray(rho_exp, dtype=float)

    if rho_calc is not None:
        calc_arr = np.asarray(rho_calc, dtype=float)
        if calc_arr.shape != exp_arr.shape:
            msg = f"Shape mismatch: rho_exp {exp_arr.shape} vs rho_calc {calc_arr.shape}."
            raise ValueError(msg)
    elif f_calc is not None and points_ang is not None:
        calc_arr = evaluate_fourier_density_at_points(
            f_calc,
            points_ang,
            cell_abc=cell_abc,
            cell_angles_deg=cell_angles_deg,
            fourier_sign=fourier_sign,
            apply_friedel_completion=apply_friedel_completion,
            exclude_origin=exclude_origin,
        ).reshape(exp_arr.shape)
    else:
        msg = "Provide either rho_calc, or both f_calc and points_ang."
        raise ValueError(msg)

    scale = 1.0
    if fit_scale:
        denom = float(np.sum(calc_arr**2))
        if denom > 0.0:
            scale = float(np.sum(exp_arr * calc_arr) / denom)

    delta_rho = (exp_arr / scale if scale != 0.0 else exp_arr) - calc_arr
    stats = {
        "scale": scale,
        "min_e_per_ang3": float(np.min(delta_rho)),
        "max_e_per_ang3": float(np.max(delta_rho)),
        "mean_e_per_ang3": float(np.mean(delta_rho)),
        "rms_e_per_ang3": float(np.sqrt(np.mean(delta_rho**2))),
    }
    return delta_rho, stats


def load_gaussian_cube(
    filepath: Path | str,
    convert_to_angstrom: bool = True,
) -> tuple[np.ndarray, np.ndarray]:
    """Load a standard Gaussian ``.cube`` volumetric density file.

    Returns ``(points, values)`` of shapes ``(Nx, Ny, Nz, 3)`` and ``(Nx, Ny, Nz)``.
    When ``convert_to_angstrom=True`` (default), converts coordinates from Bohr
    to Angstrom and density values from :math:`e/\\text{Bohr}^3` to :math:`e/\\AA^3`.
    """
    lines = Path(filepath).read_text(encoding="utf-8", errors="replace").splitlines()
    if len(lines) < 7:
        msg = f"Malformed .cube file: {filepath}"
        raise ValueError(msg)

    nat_parts = lines[2].split()
    n_atoms = abs(int(nat_parts[0]))
    origin = np.array([float(x) for x in nat_parts[1:4]], dtype=float)

    n_grid: list[int] = []
    step_vecs: list[np.ndarray] = []
    for axis_idx in range(3):
        parts = lines[3 + axis_idx].split()
        n_val = int(parts[0])
        vec = np.array([float(x) for x in parts[1:4]], dtype=float)
        # Negative count in cube header means lengths are already in Angstrom
        if n_val < 0:
            n_val = -n_val
            vec = vec / BOHR_TO_ANGSTROM
        n_grid.append(n_val)
        step_vecs.append(vec)

    nx, ny, nz = n_grid
    raw_vals: list[float] = []
    for line in lines[6 + n_atoms :]:
        raw_vals.extend(float(tok) for tok in line.split())

    expected = nx * ny * nz
    if len(raw_vals) != expected:
        msg = f"Expected {expected} voxel values in {filepath}, got {len(raw_vals)}."
        raise ValueError(msg)

    values = np.asarray(raw_vals, dtype=float).reshape(nx, ny, nz)
    ix, iy, iz = np.meshgrid(
        np.arange(nx), np.arange(ny), np.arange(nz), indexing="ij"
    )
    points = (
        origin
        + ix[..., None] * step_vecs[0]
        + iy[..., None] * step_vecs[1]
        + iz[..., None] * step_vecs[2]
    )

    if convert_to_angstrom:
        points = points * BOHR_TO_ANGSTROM
        values = values / (BOHR_TO_ANGSTROM**3)

    return points, values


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
