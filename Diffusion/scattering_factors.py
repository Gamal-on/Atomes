"""Step 3 — Aspherical atomic scattering factors :math:`f_j(\\mathbf{Q})`.

Computes Hirshfeld-partitioned atomic scattering factors by numerical Fourier
transform on the multicentre Becke–Lebedev–Gauss–Chebyshev quadrature grid:

.. math::
    f_j(\\mathbf{Q}) = \\int \\omega_j^{\\text{H}}(\\mathbf{r})\\,
        \\rho_{\\text{mol}}(\\mathbf{r})\\,
        e^{+i\\,\\mathbf{Q}\\cdot(\\mathbf{r} - \\mathbf{r}_j)}\\,d^3\\mathbf{r}

Stores results directly in ``atom_dict[atom_num]["f_j"]`` (matching the team's
shared ``ProjectState.atom_dict`` convention) so Step 5 (``Structure_Factors``)
can consume them cleanly.
"""

from __future__ import annotations

import math
import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np

BOHR_TO_ANGSTROM = 0.529177210903
ANGSTROM_TO_BOHR = 1.0 / BOHR_TO_ANGSTROM

# Standard WFN Cartesian Gaussian primitive angular momentum exponents (lx, ly, lz)
# for types 1..20 (s, p, d, f) in AIMPAC / Multiwfn / ORCA .wfn order.
_WFN_TYPE_LXYZ: dict[int, tuple[int, int, int]] = {
    1: (0, 0, 0),  # s
    2: (1, 0, 0),  # px
    3: (0, 1, 0),  # py
    4: (0, 0, 1),  # pz
    5: (2, 0, 0),  # dxx
    6: (0, 2, 0),  # dyy
    7: (0, 0, 2),  # dzz
    8: (1, 1, 0),  # dxy
    9: (1, 0, 1),  # dxz
    10: (0, 1, 1),  # dyz
    11: (3, 0, 0),  # fxxx
    12: (0, 3, 0),  # fyyy
    13: (0, 0, 3),  # fzzz
    14: (2, 1, 0),  # fxxy
    15: (2, 0, 1),  # fxxz
    16: (0, 2, 1),  # fyyz
    17: (1, 2, 0),  # fxyy
    18: (1, 0, 2),  # fxzz
    19: (0, 1, 2),  # fyzz
    20: (1, 1, 1),  # fxyz
}


@dataclass(slots=True)
class WavefunctionData:
    """Parsed AIMPAC / Multiwfn ``.wfn`` molecular wavefunction (atomic units)."""

    elements: list[str]
    atom_numbers: list[int]
    centers_bohr: np.ndarray  # (N_atoms, 3)
    charges: np.ndarray  # (N_atoms,)
    centre_assignments: np.ndarray  # (N_prim,) 0-based atom indices
    type_assignments: np.ndarray  # (N_prim,) 1-based WFN primitive types
    exponents: np.ndarray  # (N_prim,) alpha in Bohr^-2
    mo_occupations: np.ndarray  # (N_mo,)
    mo_coeffs: np.ndarray  # (N_mo, N_prim)


def _parse_fortran_floats(text: str) -> list[float]:
    return [float(tok.replace("D", "E").replace("d", "e")) for tok in text.split()]


def parse_wfn(filepath: Path | str) -> WavefunctionData:
    """Parse a ``.wfn`` file (such as ``Multiwfn_Data/urea.txt``)."""
    path = Path(filepath)
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()

    header_re = re.compile(
        r"(\d+)\s+MOL\s+ORBITALS\s+(\d+)\s+PRIMITIVES\s+(\d+)\s+NUCLEI"
    )
    nuc_re = re.compile(
        r"^\s*([A-Za-z]+)\s+(\d+)\s+\(CENTRE\s+(\d+)\)\s+"
        r"([+-]?\d+\.\d+)\s+([+-]?\d+\.\d+)\s+([+-]?\d+\.\d+)\s+"
        r"CHARGE\s*=\s*([+-]?\d+\.\d+)"
    )
    mo_re = re.compile(r"^\s*MO\s+\d+.*OCC\s+NO\s*=\s*([+-]?\d+\.\d+)")

    n_mo = n_prim = n_nuc = 0
    elements: list[str] = []
    atom_numbers: list[int] = []
    centers: list[list[float]] = []
    charges: list[float] = []
    centre_assign: list[int] = []
    type_assign: list[int] = []
    exponents: list[float] = []
    mo_occs: list[float] = []
    mo_coeffs: list[list[float]] = []

    current_mo: list[float] | None = None
    in_end = False

    for line in lines:
        if in_end:
            break
        if line.strip().startswith("END DATA"):
            if current_mo is not None:
                mo_coeffs.append(current_mo)
                current_mo = None
            in_end = True
            continue

        if n_prim == 0:
            m_hdr = header_re.search(line)
            if m_hdr:
                n_mo, n_prim, n_nuc = (
                    int(m_hdr.group(1)),
                    int(m_hdr.group(2)),
                    int(m_hdr.group(3)),
                )
                continue

        m_nuc = nuc_re.match(line)
        if m_nuc:
            elements.append(m_nuc.group(1))
            atom_numbers.append(int(m_nuc.group(2)))
            centers.append(
                [float(m_nuc.group(4)), float(m_nuc.group(5)), float(m_nuc.group(6))]
            )
            charges.append(float(m_nuc.group(7)))
            continue

        if line.startswith("CENTRE ASSIGNMENTS"):
            centre_assign.extend(int(t) - 1 for t in line[18:].split())
            continue
        if line.startswith("TYPE ASSIGNMENTS"):
            type_assign.extend(int(t) for t in line[16:].split())
            continue
        if line.startswith("EXPONENTS"):
            exponents.extend(_parse_fortran_floats(line[9:]))
            continue

        m_mo = mo_re.match(line)
        if m_mo:
            if current_mo is not None:
                mo_coeffs.append(current_mo)
            mo_occs.append(float(m_mo.group(1)))
            current_mo = []
            continue

        if current_mo is not None and line.strip():
            current_mo.extend(_parse_fortran_floats(line))

    if current_mo is not None:
        mo_coeffs.append(current_mo)

    if len(centers) != n_nuc or len(exponents) != n_prim or len(mo_coeffs) != n_mo:
        msg = (
            f"Incomplete WFN parse for {path}: nuclei={len(centers)}/{n_nuc}, "
            f"prims={len(exponents)}/{n_prim}, MOs={len(mo_coeffs)}/{n_mo}"
        )
        raise ValueError(msg)

    return WavefunctionData(
        elements=elements,
        atom_numbers=atom_numbers,
        centers_bohr=np.asarray(centers, dtype=float),
        charges=np.asarray(charges, dtype=float),
        centre_assignments=np.asarray(centre_assign, dtype=int),
        type_assignments=np.asarray(type_assign, dtype=int),
        exponents=np.asarray(exponents, dtype=float),
        mo_occupations=np.asarray(mo_occs, dtype=float),
        mo_coeffs=np.asarray(mo_coeffs, dtype=float),
    )


def evaluate_wfn_density(
    wfn: WavefunctionData,
    points_bohr: np.ndarray,
    chunk_size: int = 20000,
) -> np.ndarray:
    """Evaluate total electron density :math:`\\rho_{\\text{mol}}(\\mathbf{r})` in :math:`e/\\text{Bohr}^3`.

    Parameters
    ----------
    wfn : WavefunctionData
        Parsed molecular wavefunction in atomic units.
    points_bohr : (M, 3) ndarray
        Evaluation grid points in Bohr.
    chunk_size : int
        Number of grid points processed per vectorized batch.
    """
    pts = np.asarray(points_bohr, dtype=float)
    n_pts = pts.shape[0]
    n_prim = len(wfn.exponents)

    lx = np.array([_WFN_TYPE_LXYZ[int(t)][0] for t in wfn.type_assignments], dtype=int)
    ly = np.array([_WFN_TYPE_LXYZ[int(t)][1] for t in wfn.type_assignments], dtype=int)
    lz = np.array([_WFN_TYPE_LXYZ[int(t)][2] for t in wfn.type_assignments], dtype=int)

    rho = np.empty(n_pts, dtype=float)
    occ = wfn.mo_occupations
    coeffs_t = wfn.mo_coeffs.T  # (N_prim, N_mo)

    for start in range(0, n_pts, chunk_size):
        stop = min(start + chunk_size, n_pts)
        p = pts[start:stop]  # (B, 3)

        # Displacement from each nucleus: (B, N_atoms, 3)
        diff_atoms = p[:, np.newaxis, :] - wfn.centers_bohr[np.newaxis, :, :]
        r2_atoms = np.sum(diff_atoms**2, axis=2)  # (B, N_atoms)

        # Gather per-primitive displacements: (B, N_prim)
        c_idx = wfn.centre_assignments
        dx = diff_atoms[:, c_idx, 0]
        dy = diff_atoms[:, c_idx, 1]
        dz = diff_atoms[:, c_idx, 2]
        r2 = r2_atoms[:, c_idx]

        # Cartesian Gaussian primitives: dx^lx * dy^ly * dz^lz * exp(-alpha * r^2)
        prim = np.exp(-wfn.exponents[np.newaxis, :] * r2)
        if np.any(lx):
            nz = lx > 0
            prim[:, nz] *= np.power(dx[:, nz], lx[nz])
        if np.any(ly):
            nz = ly > 0
            prim[:, nz] *= np.power(dy[:, nz], ly[nz])
        if np.any(lz):
            nz = lz > 0
            prim[:, nz] *= np.power(dz[:, nz], lz[nz])

        # MO values: (B, N_mo) = (B, N_prim) @ (N_prim, N_mo)
        mo_vals = prim @ coeffs_t
        rho[start:stop] = np.sum(occ[np.newaxis, :] * (mo_vals**2), axis=1)

    return rho


def hkl_to_q_vectors(
    hkl_list: Sequence[tuple[int, int, int]],
    cell_abc: tuple[float, float, float] = (5.578, 5.578, 4.686),
    rotation_mol_to_crystal: np.ndarray | None = None,
    in_bohr: bool = True,
) -> np.ndarray:
    """Convert crystallographic ``(h, k, l)`` triplets to Cartesian :math:`\\mathbf{Q}` vectors.

    For an orthorhombic/tetragonal cell with lengths :math:`(a, b, c)` in Å:

    .. math::
        \\mathbf{Q}_{\\text{cryst}} = 2\\pi \\left(\\frac{h}{a}, \\frac{k}{b}, \\frac{l}{c}\\right)
        \\quad [\\text{rad}/\\AA]

    If ``rotation_mol_to_crystal`` (:math:`R`) is provided (such that
    :math:`\\mathbf{r}_{\\text{cryst}} = R\\,\\mathbf{r}_{\\text{mol}} + \\mathbf{t}`),
    the wavevectors are rotated back into the molecular frame via
    :math:`\\mathbf{Q}_{\\text{mol}} = R^T \\mathbf{Q}_{\\text{cryst}}` because
    :math:`\\mathbf{Q}_{\\text{cryst}}\\cdot R(\\mathbf{r}-\\mathbf{r}_j) =
    (R^T\\mathbf{Q}_{\\text{cryst}})\\cdot(\\mathbf{r}-\\mathbf{r}_j)`.

    If ``in_bohr=True``, multiplies by ``BOHR_TO_ANGSTROM`` so
    :math:`\\mathbf{Q}\\cdot\\mathbf{r}` is dimensionless when :math:`\\mathbf{r}`
    is in Bohr.
    """
    hkl_arr = np.asarray(hkl_list, dtype=float)
    a, b, c = cell_abc
    q_cryst = (2.0 * math.pi) * np.column_stack(
        [hkl_arr[:, 0] / a, hkl_arr[:, 1] / b, hkl_arr[:, 2] / c]
    )
    if rotation_mol_to_crystal is not None:
        q_vecs = q_cryst @ np.asarray(rotation_mol_to_crystal, dtype=float)
    else:
        q_vecs = q_cryst

    if in_bohr:
        q_vecs = q_vecs * BOHR_TO_ANGSTROM
    return q_vecs


def compute_scattering_factors(
    grid_coords: np.ndarray,
    quadrature_weights: np.ndarray,
    rho_mol: np.ndarray,
    atom_dict: dict[int, dict[str, object]],
    atom_centers: Mapping[int, np.ndarray] | Sequence[np.ndarray],
    hkl_list: Sequence[tuple[int, int, int]],
    q_vectors: np.ndarray,
    sign: int = +1,
    q_chunk_size: int = 256,
) -> dict[int, dict[str, object]]:
    """Compute aspherical atomic scattering factors :math:`f_j(h, k, l)` for every atom.

    Populates ``atom_dict[atom_num]["f_j"]`` with a dictionary mapping each
    ``(h, k, l)`` tuple to a ``complex`` scattering factor, matching the
    architecture contract ``dict_atom["f_j"]``.

    Parameters
    ----------
    grid_coords : (M, 3) ndarray
        Quadrature grid coordinates (same length unit as ``atom_centers`` and
        inverse unit of ``q_vectors``).
    quadrature_weights : (M,) ndarray
        Combined Becke × Gauss-Chebyshev × Lebedev integration weights.
    rho_mol : (M,) ndarray
        Total molecular electron density evaluated at ``grid_coords``.
    atom_dict : dict
        Mapping ``atom_num -> {"element": str, "hirshfeld_weight": (M,) ndarray, ...}``.
    atom_centers : mapping or sequence of (3,) arrays
        Nuclear coordinates for each atom (keyed by ``atom_num`` or 1-based order).
    hkl_list : sequence of (h, k, l)
        Miller indices corresponding to the rows of ``q_vectors``.
    q_vectors : (K, 3) ndarray
        Cartesian scattering vectors :math:`\\mathbf{Q}` (rad / length unit).
    sign : {+1, -1}
        Sign in the Fourier exponential :math:`\\exp(\\text{sign} \\cdot i \\mathbf{Q}\\cdot(\\mathbf{r}-\\mathbf{r}_j))`.
        Default ``+1`` matches NoSpherA2 and standard crystallographic convention.
    """
    pts = np.asarray(grid_coords, dtype=float)
    w_rho = np.asarray(quadrature_weights, dtype=float) * np.asarray(
        rho_mol, dtype=float
    )
    q_arr = np.asarray(q_vectors, dtype=float)
    hkls = [tuple(int(x) for x in hkl) for hkl in hkl_list]
    n_q = len(hkls)

    if q_arr.shape != (n_q, 3):
        msg = f"q_vectors shape {q_arr.shape} does not match len(hkl_list)={n_q}."
        raise ValueError(msg)

    atom_keys = sorted(atom_dict.keys())
    centers_map: dict[int, np.ndarray] = {}
    if isinstance(atom_centers, Mapping):
        for k in atom_keys:
            centers_map[k] = np.asarray(atom_centers[k], dtype=float)
    else:
        for idx, k in enumerate(atom_keys):
            centers_map[k] = np.asarray(atom_centers[idx], dtype=float)

    # Pre-build weighted atomic density matrix: (N_atoms, M)
    n_atoms = len(atom_keys)
    w_rho_atoms = np.empty((n_atoms, pts.shape[0]), dtype=float)
    for row, k in enumerate(atom_keys):
        w_h = np.asarray(atom_dict[k]["hirshfeld_weight"], dtype=float)
        w_rho_atoms[row] = w_rho * w_h

    # Prune negligible points for speed (preserves full accuracy)
    active = np.abs(w_rho) > 1e-18
    pts_act = pts[active]
    w_rho_atoms_act = w_rho_atoms[:, active]

    fj_matrix = np.empty((n_atoms, n_q), dtype=np.complex128)
    centers_mat = np.array([centers_map[k] for k in atom_keys], dtype=float)

    # Evaluate exp(sign * i * Q . r) in chunks of Q, then shift origin to r_j:
    # sum_m w_jm exp(i Q.(r_m - r_j)) = exp(-i Q.r_j) * sum_m w_jm exp(i Q.r_m)
    for q_start in range(0, n_q, q_chunk_size):
        q_stop = min(q_start + q_chunk_size, n_q)
        q_chunk = q_arr[q_start:q_stop]  # (Cq, 3)

        phase_pts = (sign * 1j) * (pts_act @ q_chunk.T)  # (M_act, Cq)
        exp_pts = np.exp(phase_pts)  # (M_act, Cq)
        raw_ft = w_rho_atoms_act @ exp_pts  # (N_atoms, Cq)

        # Origin shift to each nuclear centre r_j
        shift = np.exp((-sign * 1j) * (centers_mat @ q_chunk.T))  # (N_atoms, Cq)
        fj_matrix[:, q_start:q_stop] = raw_ft * shift

    for row, k in enumerate(atom_keys):
        atom_dict[k]["f_j"] = {
            hkl: complex(fj_matrix[row, col]) for col, hkl in enumerate(hkls)
        }

    return atom_dict


def load_radial_promolecule_densities(
    isolated_dir: Path | str,
    wfn: WavefunctionData,
    points_bohr: np.ndarray,
    element_files: Mapping[str, tuple[str, int]] | None = None,
    isolated_centers_bohr: np.ndarray | None = None,
) -> tuple[dict[int, dict[str, object]], np.ndarray]:
    """Interpolate spherical atomic densities from ``Multiwfn_Data/Isolated_Densities/``.

    Since isolated promolecular atomic densities are purely radial functions
    :math:`\\rho_Z^{\\text{pro}}(r)`, this builds 1D log-density radial profiles
    from the Multiwfn files and evaluates them accurately on **any** quadrature
    grid ``points_bohr``.

    Parameters
    ----------
    isolated_centers_bohr : (N_atoms, 3) ndarray, optional
        Nuclear centers used when generating ``isolated_dir/*.txt`` (i.e. from
        ``Multiwfn_Data/urea.txt``). Defaults to ``wfn.centers_bohr``; supply
        explicitly when ``wfn`` uses a different molecular geometry or frame.

    Returns ``(atom_dict, rho_promolecule)`` ready to pass directly to
    ``Partitioning.calcul_weights.hirshfeld_weight``.
    """
    base = Path(isolated_dir)
    if element_files is None:
        element_files = {
            "C": ("carbon_1.txt", 0),
            "O": ("oxygen_2.txt", 1),
            "N": ("azote_3.txt", 2),
            "H": ("hydrogen_4.txt", 3),
        }
    ref_centers = (
        wfn.centers_bohr
        if isolated_centers_bohr is None
        else np.asarray(isolated_centers_bohr, dtype=float)
    )

    radial_tables: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for elem, (fname, center_idx) in element_files.items():
        data = np.loadtxt(base / fname, skiprows=1)
        r = np.linalg.norm(data[:, :3] - ref_centers[center_idx], axis=1)
        rho = data[:, 3]
        mask = rho > 1e-30
        order = np.argsort(r[mask])
        r_sorted = r[mask][order]
        rho_sorted = rho[mask][order]
        r_unique, uniq_idx = np.unique(np.round(r_sorted, 6), return_index=True)
        radial_tables[elem] = (r_unique, np.log(rho_sorted[uniq_idx]))

    pts = np.asarray(points_bohr, dtype=float)
    atom_dict: dict[int, dict[str, object]] = {}
    rho_promol = np.zeros(pts.shape[0], dtype=float)

    for idx, (elem, atom_num) in enumerate(
        zip(wfn.elements, wfn.atom_numbers, strict=True)
    ):
        r_pts = np.linalg.norm(pts - wfn.centers_bohr[idx], axis=1)
        r_tab, log_rho_tab = radial_tables[elem]
        rho_atom = np.where(
            r_pts <= r_tab[-1],
            np.exp(np.interp(r_pts, r_tab, log_rho_tab)),
            0.0,
        )
        atom_dict[atom_num] = {
            "element": elem,
            "Z": float(wfn.charges[idx]),
            "center": wfn.centers_bohr[idx].copy(),
            "coords": pts,
            "rho": rho_atom,
        }
        rho_promol += rho_atom

    return atom_dict, rho_promol


def compute_total_electrons(
    grid_coords: np.ndarray,
    quadrature_weights: np.ndarray,
    rho_mol: np.ndarray,
    atom_dict: Mapping[int, Mapping[str, object]] | None = None,
) -> dict[str, float]:
    """Check electron conservation :math:`\\int \\rho_{\\text{mol}}\\,d^3\\mathbf{r}` and atomic Hirshfeld populations."""
    _ = grid_coords
    w_rho = np.asarray(quadrature_weights, dtype=float) * np.asarray(
        rho_mol, dtype=float
    )
    total = float(np.sum(w_rho))
    result: dict[str, float] = {"total": total}
    if atom_dict is not None:
        for k, data in sorted(atom_dict.items()):
            w_h = np.asarray(data["hirshfeld_weight"], dtype=float)
            label = f"{data.get('element', 'X')}{k}"
            result[label] = float(np.sum(w_rho * w_h))
    return result
