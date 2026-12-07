"""Parser, validator, and comparison tools for NoSpherA2 ``.tsc`` tables.

Provides a clean Python interface so the ``Atome`` pipeline can load reference
aspherical atomic scattering factors :math:`f_j(h, k, l)` produced by
ORCA + NoSpherA2 and benchmark its own Hirshfeld/Fourier reconstruction
reflection by reflection.
"""

from __future__ import annotations

import math
import re
from collections.abc import Mapping
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

# Regular expression to tokenize glued signed integers at the start of a line
# e.g. "-15-3-2" or "-15 -3 -2"
_HKL_PREFIX_RE = re.compile(r"^\s*([+-]?\d+)\s*([+-]?\d+)\s*([+-]?\d+)\s+(.*)$")


@dataclass(slots=True)
class TSCTable:
    """Structured representation of a NoSpherA2 ``.tsc`` scattering-factor table."""

    header: dict[str, str] = field(default_factory=dict)
    atom_labels: list[str] = field(default_factory=list)
    symm_mode: str = "expanded"
    symm_matrices: list[np.ndarray] = field(default_factory=list)
    factors: dict[tuple[int, int, int], dict[str, complex]] = field(
        default_factory=dict
    )

    @property
    def n_reflections(self) -> int:
        return len(self.factors)

    @property
    def n_atoms(self) -> int:
        return len(self.atom_labels)


def _parse_complex_token(token: str) -> complex:
    """Parse either ``re,im`` or a real float token into a Python ``complex``."""
    if "," in token:
        re_str, im_str = token.split(",", maxsplit=1)
        return complex(float(re_str), float(im_str))
    return complex(float(token), 0.0)


def _parse_symm_header(symm_value: str) -> tuple[str, list[np.ndarray]]:
    """Parse the ``SYMM:`` header line (``expanded`` or explicit 3x3 matrices)."""
    cleaned = symm_value.strip()
    if cleaned.lower() == "expanded":
        return "expanded", []

    matrices: list[np.ndarray] = []
    for block in cleaned.split(";"):
        nums = [float(tok) for tok in block.strip().split() if tok]
        if not nums:
            continue
        if len(nums) != 9:
            msg = f"Expected 9 entries per SYMM matrix, got {len(nums)} in {block!r}."
            raise ValueError(msg)
        matrices.append(np.array(nums, dtype=float).reshape(3, 3))
    return "matrices", matrices


def load_tsc(filepath: Path | str) -> TSCTable:
    """Parse a NoSpherA2 ``.tsc`` text file into a :class:`TSCTable`.

    Supports both ``SCATTERERS:`` / ``SCATTERING_FACTORS:`` / ``SCATTERER_IDS:``
    label headers, ``SYMM: expanded`` as well as explicit symmetry matrices,
    and complex ``re,im`` entries.
    """
    path = Path(filepath)
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()

    header: dict[str, str] = {}
    atom_labels: list[str] = []
    symm_mode = "expanded"
    symm_matrices: list[np.ndarray] = []
    factors: dict[tuple[int, int, int], dict[str, complex]] = {}

    in_data = False
    for raw_line in lines:
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue

        if not in_data:
            if line.upper() == "DATA:":
                in_data = True
                continue
            if ":" in line:
                key, val = line.split(":", maxsplit=1)
                key_u = key.strip().upper()
                val_s = val.strip()
                header[key_u] = val_s
                if key_u in {"SCATTERERS", "SCATTERING_FACTORS", "SCATTERER_IDS"}:
                    atom_labels = val_s.split()
                elif key_u == "SYMM":
                    symm_mode, symm_matrices = _parse_symm_header(val_s)
            continue

        match = _HKL_PREFIX_RE.match(line)
        if not match:
            msg = f"Malformed DATA line in {path}: {line!r}"
            raise ValueError(msg)

        h, k, l = int(match.group(1)), int(match.group(2)), int(match.group(3))
        tokens = match.group(4).split()
        if not atom_labels:
            atom_labels = [f"A{i + 1}" for i in range(len(tokens))]
        if len(tokens) != len(atom_labels):
            msg = (
                f"Expected {len(atom_labels)} scattering factors for {(h, k, l)}, "
                f"got {len(tokens)}."
            )
            raise ValueError(msg)

        factors[(h, k, l)] = {
            label: _parse_complex_token(tok)
            for label, tok in zip(atom_labels, tokens, strict=True)
        }

    return TSCTable(
        header=header,
        atom_labels=atom_labels,
        symm_mode=symm_mode,
        symm_matrices=symm_matrices,
        factors=factors,
    )


def sin_theta_over_lambda(
    hkl: tuple[int, int, int],
    cell_abc: tuple[float, float, float] = (5.578, 5.578, 4.686),
) -> float:
    """Compute :math:`\\sin(\\theta)/\\lambda` (in :math:`\\AA^{-1}`) for an orthorhombic/tetragonal cell."""
    h, k, l = hkl
    a, b, c = cell_abc
    d_inv = math.sqrt((h / a) ** 2 + (k / b) ** 2 + (l / c) ** 2)
    return 0.5 * d_inv


def validate_tsc(
    tsc: TSCTable,
    cell_abc: tuple[float, float, float] = (5.578, 5.578, 4.686),
) -> dict[str, object]:
    """Run automated sanity checks on a parsed :class:`TSCTable`.

    Checks:
    - Non-empty table and non-empty atom labels.
    - No ``NaN`` or ``Inf`` real/imaginary components.
    - Consistent atom column set across all reflections.
    - Physical decay of mean :math:`|f_j|` from low to high :math:`\\sin\\theta/\\lambda`.
    """
    if tsc.n_reflections == 0:
        msg = "TSC table contains zero reflections."
        raise ValueError(msg)
    if tsc.n_atoms == 0:
        msg = "TSC table contains zero atom labels."
        raise ValueError(msg)

    expected_keys = set(tsc.atom_labels)
    low_angle: dict[str, list[float]] = {lbl: [] for lbl in tsc.atom_labels}
    high_angle: dict[str, list[float]] = {lbl: [] for lbl in tsc.atom_labels}

    for hkl, atom_map in tsc.factors.items():
        if set(atom_map.keys()) != expected_keys:
            msg = f"Inconsistent atom labels at reflection {hkl}."
            raise ValueError(msg)
        stol = sin_theta_over_lambda(hkl, cell_abc)
        for lbl, val in atom_map.items():
            if not (math.isfinite(val.real) and math.isfinite(val.imag)):
                msg = f"Non-finite scattering factor {val} at {hkl} for {lbl}."
                raise ValueError(msg)
            mag = abs(val)
            if stol <= 0.35:
                low_angle[lbl].append(mag)
            elif stol >= 0.80:
                high_angle[lbl].append(mag)

    decay_ok: dict[str, bool] = {}
    for lbl in tsc.atom_labels:
        if low_angle[lbl] and high_angle[lbl]:
            decay_ok[lbl] = float(np.mean(low_angle[lbl])) > float(
                np.mean(high_angle[lbl])
            )
        else:
            decay_ok[lbl] = True

    return {
        "n_reflections": tsc.n_reflections,
        "n_atoms": tsc.n_atoms,
        "atom_labels": list(tsc.atom_labels),
        "all_finite": True,
        "physical_decay_ok": all(decay_ok.values()),
        "decay_by_atom": decay_ok,
    }


def compare_with_tsc(
    fj_computed: Mapping[tuple[int, int, int], Mapping[str, complex]],
    tsc: TSCTable,
    label_map: Mapping[str, str] | None = None,
    conjugate_computed: bool = False,
    cell_abc: tuple[float, float, float] = (5.578, 5.578, 4.686),
    stol_bins: tuple[float, ...] = (0.0, 0.3, 0.6, 0.9, 1.5),
) -> dict[str, object]:
    """Compare computed aspherical scattering factors against a NoSpherA2 ``.tsc``.

    Parameters
    ----------
    fj_computed : mapping
        ``{(h, k, l): {computed_label: complex}}``.
    tsc : TSCTable
        Reference table loaded via :func:`load_tsc`.
    label_map : mapping, optional
        Maps ``computed_label -> tsc_label`` (e.g. ``{"O2": "O1", "N3": "N1"}``).
        If omitted, identical labels are matched directly.
    conjugate_computed : bool
        Set ``True`` if your Fourier transform uses the opposite sign convention
        (:math:`e^{-2\\pi i \\mathbf{h}\\cdot(\\mathbf{r}-\\mathbf{r}_j)}` vs
        :math:`e^{+2\\pi i \\mathbf{h}\\cdot(\\mathbf{r}-\\mathbf{r}_j)}`).
    cell_abc : tuple[float, float, float]
        Unit-cell lengths in Angstrom for :math:`\\sin\\theta/\\lambda` binning.
    stol_bins : tuple[float, ...]
        Bin edges in :math:`\\AA^{-1}` for resolution-shell error statistics.
    """
    common_hkls = sorted(set(fj_computed.keys()) & set(tsc.factors.keys()))
    if not common_hkls:
        msg = "No common (h, k, l) reflections between computed factors and TSC table."
        raise ValueError(msg)

    if label_map is None:
        sample = fj_computed[common_hkls[0]]
        common_labels = [lbl for lbl in tsc.atom_labels if lbl in sample]
        mapping = {lbl: lbl for lbl in common_labels}
    else:
        mapping = dict(label_map)

    if not mapping:
        msg = "No matching atom labels found; provide an explicit label_map."
        raise ValueError(msg)

    per_atom: dict[str, dict[str, float]] = {}
    all_diffs: list[float] = []
    all_refs: list[float] = []
    shell_diffs: dict[str, list[float]] = {
        f"[{stol_bins[i]:.2f}, {stol_bins[i + 1]:.2f})": []
        for i in range(len(stol_bins) - 1)
    }

    for comp_lbl, ref_lbl in mapping.items():
        diffs: list[float] = []
        refs: list[float] = []
        for hkl in common_hkls:
            val_c = complex(fj_computed[hkl][comp_lbl])
            if conjugate_computed:
                val_c = val_c.conjugate()
            val_r = tsc.factors[hkl][ref_lbl]
            err = abs(val_c - val_r)
            ref_mag = abs(val_r)
            diffs.append(err)
            refs.append(ref_mag)
            all_diffs.append(err)
            all_refs.append(ref_mag)

            stol = sin_theta_over_lambda(hkl, cell_abc)
            for i in range(len(stol_bins) - 1):
                if stol_bins[i] <= stol < stol_bins[i + 1]:
                    shell_diffs[f"[{stol_bins[i]:.2f}, {stol_bins[i + 1]:.2f})"].append(
                        err
                    )
                    break

        diffs_arr = np.asarray(diffs, dtype=float)
        refs_arr = np.asarray(refs, dtype=float)
        ref_sum = float(np.sum(refs_arr))
        per_atom[ref_lbl] = {
            "max_abs_err": float(np.max(diffs_arr)),
            "rms_err": float(np.sqrt(np.mean(diffs_arr**2))),
            "r_factor": float(np.sum(diffs_arr) / ref_sum) if ref_sum > 0 else 0.0,
        }

    all_diffs_arr = np.asarray(all_diffs, dtype=float)
    all_refs_arr = np.asarray(all_refs, dtype=float)
    total_ref = float(np.sum(all_refs_arr))

    by_shell = {
        shell: {
            "count": len(vals),
            "rms_err": float(np.sqrt(np.mean(np.square(vals)))) if vals else 0.0,
            "max_abs_err": float(np.max(vals)) if vals else 0.0,
        }
        for shell, vals in shell_diffs.items()
    }

    return {
        "n_common_reflections": len(common_hkls),
        "global": {
            "max_abs_err": float(np.max(all_diffs_arr)),
            "rms_err": float(np.sqrt(np.mean(all_diffs_arr**2))),
            "r_factor": float(np.sum(all_diffs_arr) / total_ref)
            if total_ref > 0
            else 0.0,
        },
        "per_atom": per_atom,
        "by_stol_shell": by_shell,
    }
