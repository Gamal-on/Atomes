"""Steps 4 & 5 — Debye–Waller factors and crystal structure factors :math:`F(h, k, l)`.

Replaces the prototype draft ``Structure_Factors/experimental`` with a clean,
tested, vectorized implementation supporting:

1. **Static structure factors (:math:`T = 0\\text{ K}`, :math:`T_j = 1`)** —
   enables direct validation of Steps 1–3 (``Grid`` + ``HAR`` + ``Diffusion``)
   against CRYSTAL14 ``X-RAY STATIC STRUCTURE FACTORS``.
2. **Harmonic Debye–Waller factors** using either:
   - ADP tensors parsed directly from CRYSTAL14 (``Data_FS/FS Théorique + Phase.out``), or
   - Birkedal *et al.* (2004) 123 K ADP tensors symmetrically propagated across
     all 16 atoms of the :math:`P\\bar{4}2_1m` unit cell via
     :math:`U_j = R_g\\,U_a\\,R_g^T`.
3. **Optional anharmonic Gram–Charlier expansion (orders 3 & 4)** following
   ``INTEGRATION_ANHARMONICITE.md``.
4. **Direct integration with ``dict_atom["f_j"]``** from ``Diffusion/scattering_factors.py``.
"""

from __future__ import annotations

import math
import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np

# Space group P -4 21 m (No. 113): 8 symmetry operations (R_g, t_g)
# Matches Data_FS/urea_pack.cif and CRYSTAL14 origin choice.
P421M_SYMOPS: tuple[tuple[np.ndarray, np.ndarray], ...] = (
    (np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=float), np.array([0.0, 0.0, 0.0])),
    (np.array([[-1, 0, 0], [0, 1, 0], [0, 0, -1]], dtype=float), np.array([0.5, 0.5, 0.0])),
    (np.array([[-1, 0, 0], [0, -1, 0], [0, 0, 1]], dtype=float), np.array([0.0, 0.0, 0.0])),
    (np.array([[1, 0, 0], [0, -1, 0], [0, 0, -1]], dtype=float), np.array([0.5, 0.5, 0.0])),
    (np.array([[0, -1, 0], [1, 0, 0], [0, 0, -1]], dtype=float), np.array([0.0, 0.0, 0.0])),
    (np.array([[0, 1, 0], [1, 0, 0], [0, 0, 1]], dtype=float), np.array([0.5, 0.5, 0.0])),
    (np.array([[0, 1, 0], [-1, 0, 0], [0, 0, -1]], dtype=float), np.array([0.0, 0.0, 0.0])),
    (np.array([[0, -1, 0], [-1, 0, 0], [0, 0, 1]], dtype=float), np.array([0.5, 0.5, 0.0])),
)

# Operation mapping Molecule A (0, 1/2, z_C) -> Molecule B (1/2, 0, -z_C):
# (1/2 - x, 1/2 + y, -z) mod 1
MOL_A_TO_B_ROT = np.array([[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, -1.0]])
MOL_A_TO_B_TRANS = np.array([0.5, 0.5, 0.0])

# Birkedal et al. (2004) ADP tensors U_ij (in Angstrom^2) at T = 123 K
# for the 5 asymmetric-unit atoms of Molecule A in P -4 21 m.
BIRKEDAL_123K_U_ANG2: dict[str, np.ndarray] = {
    "C1": 1e-4 * np.array([[147.0, 1.0, 0.0], [1.0, 147.0, 0.0], [0.0, 0.0, 65.0]]),
    "O1": 1e-4 * np.array([[197.0, 17.0, 0.0], [17.0, 197.0, 0.0], [0.0, 0.0, 63.0]]),
    "N1": 1e-4
    * np.array([[286.0, -147.0, 0.0], [-147.0, 286.0, 2.0], [0.0, 2.0, 95.0]]),
    "H1": 1e-4
    * np.array([[440.0, -222.0, -31.0], [-222.0, 440.0, -31.0], [-31.0, -31.0, 216.0]]),
    "H2": 1e-4
    * np.array([[430.0, -158.0, 19.0], [-158.0, 430.0, 19.0], [19.0, 19.0, 140.0]]),
}


@dataclass(slots=True)
class UnitCellAtom:
    """Single atom in the full crystal unit cell (e.g. 16 atoms for urea)."""

    label: str
    asym_label: str
    element: str
    fract_coords: np.ndarray  # (3,) fractional coordinates in [0, 1)
    symop_rot: np.ndarray  # (3, 3) rotation R_g from asymmetric unit to this atom
    symop_trans: np.ndarray  # (3,) translation t_g
    u_tensor_ang2: np.ndarray | None = None  # (3, 3) U_ij in Angstrom^2


def expand_asymmetric_unit(
    asym_atoms: Sequence[tuple[str, str, Sequence[float]]],
    u_tensors_asym: Mapping[str, np.ndarray] | None = None,
    symops: Sequence[tuple[np.ndarray, np.ndarray]] = P421M_SYMOPS,
    tol: float = 1e-3,
) -> list[UnitCellAtom]:
    """Expand asymmetric-unit atoms into the full unit cell using space-group symmetry.

    Deduplicates special-position images (Wyckoff 2c, 4e) modulo 1 and
    propagates ADP tensors via :math:`U_j = R_g\\,U_a\\,R_g^T`.
    """
    cell_atoms: list[UnitCellAtom] = []
    for asym_label, elem, xyz in asym_atoms:
        r_a = np.asarray(xyz, dtype=float)
        u_a = (
            np.asarray(u_tensors_asym[asym_label], dtype=float)
            if u_tensors_asym is not None and asym_label in u_tensors_asym
            else None
        )
        seen_for_site: list[np.ndarray] = []
        img_idx = 0
        for rot, trans in symops:
            r_img = np.mod(rot @ r_a + trans, 1.0)
            # Snap values very close to 1.0 back to 0.0
            r_img = np.where(np.isclose(r_img, 1.0, atol=tol), 0.0, r_img)

            is_dup = False
            for prev in seen_for_site:
                delta = np.abs(r_img - prev)
                delta = np.minimum(delta, 1.0 - delta)
                if np.linalg.norm(delta) < tol:
                    is_dup = True
                    break
            if is_dup:
                continue

            seen_for_site.append(r_img)
            img_idx += 1
            u_img = rot @ u_a @ rot.T if u_a is not None else None
            cell_atoms.append(
                UnitCellAtom(
                    label=f"{asym_label}_{img_idx}",
                    asym_label=asym_label,
                    element=elem,
                    fract_coords=r_img,
                    symop_rot=rot.copy(),
                    symop_trans=trans.copy(),
                    u_tensor_ang2=u_img,
                )
            )
    return cell_atoms


def parse_crystal14_adps(filepath: Path | str) -> list[np.ndarray]:
    """Parse the 16 anisotropic ADP tensors (in :math:`\\AA^2`) from CRYSTAL14 ``.out``.

    Reads the ``(10^-4 ang^2)`` columns printed under each ``ATOM: k`` block
    in ``Data_FS/FS Théorique + Phase.out``.
    """
    lines = Path(filepath).read_text(encoding="utf-8", errors="replace").splitlines()
    atom_re = re.compile(r"^\s*ATOM:\s+(\d+)\s*$")
    adps: list[np.ndarray] = []

    idx = 0
    while idx < len(lines):
        if atom_re.match(lines[idx]):
            rows: list[list[float]] = []
            scan = idx + 1
            while scan < len(lines) and len(rows) < 3:
                parts = lines[scan].split()
                if len(parts) == 6:
                    try:
                        # Last 3 columns are in 10^-4 Angstrom^2; first 3 are in Bohr^2
                        # Use the higher-precision Bohr^2 columns converted to Angstrom^2!
                        bohr2_to_ang2 = 0.529177210903**2
                        row_vals = [float(parts[j]) * bohr2_to_ang2 for j in range(3)]
                        rows.append(row_vals)
                    except ValueError:
                        pass
                scan += 1
            if len(rows) == 3:
                adps.append(np.asarray(rows, dtype=float))
            idx = scan
            continue
        idx += 1

    return adps


def debye_waller_harmonic(
    hkl_array: np.ndarray,
    u_tensor_ang2: np.ndarray,
    cell_abc: tuple[float, float, float] = (5.578, 5.578, 4.686),
) -> np.ndarray:
    """Compute harmonic Debye–Waller factor :math:`T_j^{\\text{harm}}(\\mathbf{h})` for an orthorhombic/tetragonal cell.

    .. math::
        T_j^{\\text{harm}}(\\mathbf{h}) =
            \\exp\\!\\left(-2\\pi^2 \\sum_{p,q=1}^{3} h_p h_q\\, a_p^* a_q^*\\, U_j^{pq}\\right)

    where :math:`a_p^* = 1 / a_p` (in :math:`\\AA^{-1}`) and :math:`U_j^{pq}` is in :math:`\\AA^2`.
    """
    hkl = np.asarray(hkl_array, dtype=float)
    a, b, c = cell_abc
    g_star = np.column_stack([hkl[:, 0] / a, hkl[:, 1] / b, hkl[:, 2] / c])
    u = np.asarray(u_tensor_ang2, dtype=float)
    quad = np.einsum("ni,ij,nj->n", g_star, u, g_star)
    return np.exp(-2.0 * (math.pi**2) * quad)


def debye_waller_gram_charlier(
    hkl_array: np.ndarray,
    u_tensor_ang2: np.ndarray,
    cell_abc: tuple[float, float, float] = (5.578, 5.578, 4.686),
    c_tensor: np.ndarray | None = None,
    d_tensor: np.ndarray | None = None,
) -> np.ndarray:
    """Compute anharmonic Debye–Waller factor with Gram–Charlier orders 3 and 4.

    Follows ``INTEGRATION_ANHARMONICITE.md``:
    ``c_tensor`` (3, 3, 3) and ``d_tensor`` (3, 3, 3, 3) are dimensionless
    crystallographic Gram–Charlier coefficients multiplying ``h_p h_q h_r`` and
    ``h_p h_q h_r h_s`` directly.
    """
    t_harm = debye_waller_harmonic(hkl_array, u_tensor_ang2, cell_abc).astype(
        np.complex128
    )
    hkl = np.asarray(hkl_array, dtype=float)
    corr = np.ones(hkl.shape[0], dtype=np.complex128)
    if c_tensor is not None:
        c3 = np.einsum("ni,nj,nk,ijk->n", hkl, hkl, hkl, np.asarray(c_tensor))
        corr += (((2j * math.pi) ** 3) / 6.0) * c3
    if d_tensor is not None:
        d4 = np.einsum(
            "ni,nj,nk,nl,ijkl->n", hkl, hkl, hkl, hkl, np.asarray(d_tensor)
        )
        corr += (((2j * math.pi) ** 4) / 24.0) * d4
    return t_harm * corr


def compute_structure_factors_from_tsc(
    hkl_list: Sequence[tuple[int, int, int]],
    cell_atoms: Sequence[UnitCellAtom],
    tsc_factors: Mapping[tuple[int, int, int], Mapping[str, complex]],
    cell_abc: tuple[float, float, float] = (5.578, 5.578, 4.686),
    static: bool = True,
    phase_sign: int = +1,
) -> dict[tuple[int, int, int], complex]:
    """Compute unit-cell structure factors :math:`F(h, k, l)` from asymmetric-unit :math:`f_a(h', k', l')`.

    For each symmetry-generated atom :math:`j` obtained via :math:`(R_g, \\mathbf{t}_g)`
    from asymmetric-unit atom :math:`a`, uses :math:`f_j(\\mathbf{h}) = f_a(R_g^T \\mathbf{h})`,
    applying Friedel conjugation :math:`f_a(-\\mathbf{h}') = f_a^*(\\mathbf{h}')` when
    only the opposite hemisphere is stored.

    ``phase_sign=+1`` matches NoSpherA2 / IUCr (:math:`e^{+2\\pi i\\,\\mathbf{h}\\cdot\\mathbf{r}}`);
    ``phase_sign=-1`` matches CRYSTAL14 (:math:`e^{-2\\pi i\\,\\mathbf{h}\\cdot\\mathbf{r}}`,
    also conjugating ``f_j`` accordingly).
    """
    hkls = [tuple(int(x) for x in hkl) for hkl in hkl_list]
    hkl_arr = np.asarray(hkls, dtype=float)
    n_refl = len(hkls)
    f_total = np.zeros(n_refl, dtype=np.complex128)

    for atom in cell_atoms:
        # Phase factor exp(phase_sign * 2*pi*i * h . r_j)
        phase = np.exp((phase_sign * 2j * math.pi) * (hkl_arr @ atom.fract_coords))

        # Debye-Waller factor
        if static or atom.u_tensor_ang2 is None:
            dw = np.ones(n_refl, dtype=np.complex128)
        else:
            dw = debye_waller_harmonic(hkl_arr, atom.u_tensor_ang2, cell_abc)

        # Lookup f_j(h) = f_a(R_g^T h)
        rt = atom.symop_rot.T
        fj_vals = np.empty(n_refl, dtype=np.complex128)
        for idx, hkl in enumerate(hkls):
            h_rot = tuple(int(round(x)) for x in (rt @ np.asarray(hkl, dtype=float)))
            if h_rot in tsc_factors:
                val = complex(tsc_factors[h_rot][atom.asym_label])
            else:
                neg_h = (-h_rot[0], -h_rot[1], -h_rot[2])
                if neg_h in tsc_factors:
                    val = complex(tsc_factors[neg_h][atom.asym_label]).conjugate()
                else:
                    msg = (
                        f"Missing symmetry-equivalent reflection {h_rot} (or {neg_h}) "
                        f"in scattering factors for atom {atom.label} at hkl={hkl}."
                    )
                    raise KeyError(msg)
            fj_vals[idx] = val.conjugate() if phase_sign == -1 else val

        f_total += fj_vals * dw * phase

    return {hkl: complex(f_total[i]) for i, hkl in enumerate(hkls)}


def compute_structure_factors_from_atom_dict(
    atom_dict: Mapping[int, Mapping[str, object]],
    mol_a_fract_coords: Mapping[int, Sequence[float]] | Sequence[Sequence[float]],
    hkl_list: Sequence[tuple[int, int, int]],
    cell_abc: tuple[float, float, float] = (5.578, 5.578, 4.686),
    static: bool = True,
    u_tensors_mol_a: Mapping[int, np.ndarray] | None = None,
    include_molecule_b: bool = True,
    phase_sign: int = +1,
) -> dict[tuple[int, int, int], complex]:
    """Compute crystal :math:`F(h, k, l)` directly from ``atom_dict[k]["f_j"]`` (Step 3 output).

    Bridges Step 3 (``Diffusion``) and Step 5 (``Structure``) cleanly:
    - Reads ``atom_dict[k]["f_j"][(h, k, l)]`` for all 8 atoms of Molecule A.
    - When ``include_molecule_b=True`` (urea :math:`P\\bar{4}2_1m`, Z = 2), adds
      Molecule B via the symmetry operation ``(1/2 - x, 1/2 + y, -z)`` using
      :math:`f_j^B(\\mathbf{h}) = f_j^A(-h, k, -l)` (with Friedel fallback).
    - ``phase_sign=+1`` matches NoSpherA2 / IUCr; ``phase_sign=-1`` matches CRYSTAL14.
    """
    hkls = [tuple(int(x) for x in hkl) for hkl in hkl_list]
    hkl_arr = np.asarray(hkls, dtype=float)
    n_refl = len(hkls)
    atom_keys = sorted(atom_dict.keys())

    coords_map: dict[int, np.ndarray] = {}
    if isinstance(mol_a_fract_coords, Mapping):
        for k in atom_keys:
            coords_map[k] = np.asarray(mol_a_fract_coords[k], dtype=float)
    else:
        for i, k in enumerate(atom_keys):
            coords_map[k] = np.asarray(mol_a_fract_coords[i], dtype=float)

    f_total = np.zeros(n_refl, dtype=np.complex128)

    for k in atom_keys:
        fj_dict = atom_dict[k]["f_j"]
        if not isinstance(fj_dict, Mapping):
            msg = f"atom_dict[{k}]['f_j'] must be a mapping {{(h, k, l): complex}}."
            raise TypeError(msg)

        r_a = coords_map[k]
        u_a = u_tensors_mol_a[k] if u_tensors_mol_a and k in u_tensors_mol_a else None

        # Molecule A contribution
        fj_a = np.array([complex(fj_dict[hkl]) for hkl in hkls], dtype=np.complex128)
        if phase_sign == -1:
            fj_a = fj_a.conjugate()
        dw_a = (
            np.ones(n_refl, dtype=np.complex128)
            if (static or u_a is None)
            else debye_waller_harmonic(hkl_arr, u_a, cell_abc)
        )
        phase_a = np.exp((phase_sign * 2j * math.pi) * (hkl_arr @ r_a))
        f_total += fj_a * dw_a * phase_a

        if include_molecule_b:
            r_b = np.mod(MOL_A_TO_B_ROT @ r_a + MOL_A_TO_B_TRANS, 1.0)
            u_b = MOL_A_TO_B_ROT @ u_a @ MOL_A_TO_B_ROT.T if u_a is not None else None
            fj_b = np.empty(n_refl, dtype=np.complex128)
            for idx, (h, kk, l) in enumerate(hkls):
                h_b = (-h, kk, -l)
                if h_b in fj_dict:
                    val = complex(fj_dict[h_b])
                elif (h, -kk, l) in fj_dict:
                    val = complex(fj_dict[(h, -kk, l)]).conjugate()
                else:
                    msg = (
                        f"Missing symmetry reflection {h_b} (or {(h, -kk, l)}) "
                        f"in atom_dict[{k}]['f_j'] for Molecule B."
                    )
                    raise KeyError(msg)
                fj_b[idx] = val.conjugate() if phase_sign == -1 else val
            dw_b = (
                np.ones(n_refl, dtype=np.complex128)
                if (static or u_b is None)
                else debye_waller_harmonic(hkl_arr, u_b, cell_abc)
            )
            phase_b = np.exp((phase_sign * 2j * math.pi) * (hkl_arr @ r_b))
            f_total += fj_b * dw_b * phase_b

    return {hkl: complex(f_total[i]) for i, hkl in enumerate(hkls)}


def compare_structure_factors(
    f_calc: Mapping[tuple[int, int, int], complex],
    f_ref: Mapping[tuple[int, int, int], complex | Sequence[float]],
    exclude_origin: bool = True,
) -> dict[str, float | int]:
    """Compare calculated structure factors against a reference (e.g. CRYSTAL14).

    Accepts reference values either as ``complex`` or as ``[re, im, phase]``
    lists (the format produced by ``Residual_Densities/Importation facteur de structure théorique et phases.py``).
    """
    common = sorted(set(f_calc.keys()) & set(f_ref.keys()))
    if exclude_origin and (0, 0, 0) in common:
        common.remove((0, 0, 0))
    if not common:
        msg = "No common (h, k, l) reflections between f_calc and f_ref."
        raise ValueError(msg)

    calc_arr = np.array([complex(f_calc[h]) for h in common], dtype=np.complex128)
    ref_list: list[complex] = []
    for h in common:
        val = f_ref[h]
        if isinstance(val, (complex, np.complexfloating)):
            ref_list.append(complex(val))
        else:
            ref_list.append(complex(float(val[0]), float(val[1])))
    ref_arr = np.array(ref_list, dtype=np.complex128)

    abs_c = np.abs(calc_arr)
    abs_r = np.abs(ref_arr)
    sum_abs_r = float(np.sum(abs_r))

    r1_amp = float(np.sum(np.abs(abs_c - abs_r)) / sum_abs_r) if sum_abs_r > 0 else 0.0
    r_complex = (
        float(np.sum(np.abs(calc_arr - ref_arr)) / sum_abs_r) if sum_abs_r > 0 else 0.0
    )
    rms_amp = float(np.sqrt(np.mean((abs_c - abs_r) ** 2)))
    rms_complex = float(np.sqrt(np.mean(np.abs(calc_arr - ref_arr) ** 2)))

    return {
        "n_reflections": len(common),
        "r1_amplitude": r1_amp,
        "r_complex": r_complex,
        "rms_amplitude": rms_amp,
        "rms_complex": rms_complex,
    }
