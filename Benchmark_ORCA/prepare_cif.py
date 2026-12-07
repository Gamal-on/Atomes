"""Prepare crystal-aligned CIF and ORCA inputs from ``Multiwfn_Data/urea.txt``.

Aligns the gas-phase urea molecule from ``Multiwfn_Data/urea.txt`` onto Molecule A
of the tetragonal ``P -4 21 m`` crystal cell without altering a single internal
bond length or angle (strict rigid-body rotation + translation).
"""

from __future__ import annotations

import json
import math
import re
from pathlib import Path

import numpy as np

BOHR_TO_ANGSTROM = 0.529177210903
ANGSTROM_TO_BOHR = 1.0 / BOHR_TO_ANGSTROM

# Default CRYSTAL14 (148 K) unit cell used in Residual_Densities/
DEFAULT_CELL_A = 5.578
DEFAULT_CELL_B = 5.578
DEFAULT_CELL_C = 4.686
DEFAULT_CARBON_FRACT_Z = 0.3282


def read_wfn_nuclei(wfn_path: Path | str) -> list[dict[str, object]]:
    """Parse nuclear coordinates (in Bohr) from a Multiwfn ``.wfn``/``.txt`` file."""
    path = Path(wfn_path)
    pattern = re.compile(
        r"^\s*([A-Za-z]+)\s+(\d+)\s+\(CENTRE\s+(\d+)\)\s+"
        r"([+-]?\d+\.\d+)\s+([+-]?\d+\.\d+)\s+([+-]?\d+\.\d+)\s+"
        r"CHARGE\s*=\s*([+-]?\d+\.\d+)"
    )
    atoms: list[dict[str, object]] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        match = pattern.match(line)
        if match:
            atoms.append(
                {
                    "element": match.group(1),
                    "index": int(match.group(2)),
                    "coords_bohr": np.array(
                        [
                            float(match.group(4)),
                            float(match.group(5)),
                            float(match.group(6)),
                        ],
                        dtype=float,
                    ),
                    "charge": float(match.group(7)),
                }
            )
    if len(atoms) != 8:
        msg = f"Expected 8 nuclei in {wfn_path}, found {len(atoms)}."
        raise ValueError(msg)
    return atoms


def rigid_transform_mol_to_crystal(
    atoms: list[dict[str, object]],
    cell_a: float = DEFAULT_CELL_A,
    cell_b: float = DEFAULT_CELL_B,
    cell_c: float = DEFAULT_CELL_C,
    carbon_fract_z: float = DEFAULT_CARBON_FRACT_Z,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compute rigid transform mapping ``urea.txt`` (yOz plane) onto Molecule A.

    In ``urea.txt``, C->O lies along +z and the molecular plane is yOz (x = 0).
    In ``P -4 21 m``, Molecule A sits at C1 = (0, 1/2, z_C) with C->O along +z
    and the molecular plane on the diagonal mirror y - x = 1/2 (45 deg from +x).
    Rotating around z by -45 deg maps (0, y, z) -> (y/sqrt(2), y/sqrt(2), z).

    Returns
    -------
    R : (3, 3) ndarray
        Orthogonal rotation matrix ``R_mol_to_crystal`` (det = +1).
    t_ang : (3,) ndarray
        Translation vector in Angstrom such that ``r_cryst = r_mol @ R.T + t_ang``.
    coords_cryst_ang : (8, 3) ndarray
        Transformed Cartesian coordinates in Angstrom.
    coords_fract : (8, 3) ndarray
        Corresponding fractional coordinates in the tetragonal cell.
    """
    coords_mol_ang = np.array(
        [np.asarray(atom["coords_bohr"]) * BOHR_TO_ANGSTROM for atom in atoms],
        dtype=float,
    )
    c_idx = next(i for i, a in enumerate(atoms) if a["element"] == "C")
    c_mol = coords_mol_ang[c_idx]

    inv_sqrt2 = 1.0 / math.sqrt(2.0)
    rotation = np.array(
        [
            [inv_sqrt2, inv_sqrt2, 0.0],
            [-inv_sqrt2, inv_sqrt2, 0.0],
            [0.0, 0.0, 1.0],
        ],
        dtype=float,
    )
    c_target = np.array([0.0, 0.5 * cell_b, carbon_fract_z * cell_c], dtype=float)
    translation = c_target - rotation @ c_mol

    coords_cryst_ang = coords_mol_ang @ rotation.T + translation
    coords_fract = coords_cryst_ang / np.array([cell_a, cell_b, cell_c], dtype=float)
    return rotation, translation, coords_cryst_ang, coords_fract


def write_cif(
    output_path: Path,
    coords_fract: np.ndarray,
    cell_a: float = DEFAULT_CELL_A,
    cell_b: float = DEFAULT_CELL_B,
    cell_c: float = DEFAULT_CELL_C,
) -> None:
    """Write a clean ``P -4 21 m`` CIF containing the 5 asymmetric-unit atoms.

    Atom order in ``urea.txt``:
        0: C1, 1: O2, 2: N3, 3: H4, 4: H5, 5: N6, 6: H7, 7: H8.
    The asymmetric unit consists of indices 0..4 (``C1, O1, N1, H1, H2``);
    symmetry operation ``1/2-y, 1/2-x, z`` reproduces ``N6, H7, H8`` exactly.
    """
    asym_atoms = [
        ("C1", "C", coords_fract[0]),
        ("O1", "O", coords_fract[1]),
        ("N1", "N", coords_fract[2]),
        ("H1", "H", coords_fract[3]),
        ("H2", "H", coords_fract[4]),
    ]
    volume = cell_a * cell_b * cell_c
    lines = [
        "data_urea_gas_in_cell",
        "_symmetry_cell_setting           tetragonal",
        "_symmetry_space_group_name_H-M   'P -4 21 m'",
        "_symmetry_Int_Tables_number      113",
        "_space_group_name_Hall           'P -4 2ab'",
        "loop_",
        "_space_group_symop_operation_xyz",
        "x,y,z",
        "1/2-x,1/2+y,-z",
        "-x,-y,z",
        "1/2+x,1/2-y,-z",
        "-y,x,-z",
        "1/2+y,1/2+x,z",
        "y,-x,-z",
        "1/2-y,1/2-x,z",
        f"_cell_length_a                   {cell_a:.6f}",
        f"_cell_length_b                   {cell_b:.6f}",
        f"_cell_length_c                   {cell_c:.6f}",
        "_cell_angle_alpha                90.000000",
        "_cell_angle_beta                 90.000000",
        "_cell_angle_gamma                90.000000",
        f"_cell_volume                     {volume:.6f}",
        "loop_",
        "_atom_site_label",
        "_atom_site_type_symbol",
        "_atom_site_fract_x",
        "_atom_site_fract_y",
        "_atom_site_fract_z",
    ]
    for label, elem, (fx, fy, fz) in asym_atoms:
        lines.append(f"{label:<4s} {elem:<2s} {fx:12.8f} {fy:12.8f} {fz:12.8f}")
    lines.append("")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_orca_aligned_input(
    output_path: Path,
    atoms: list[dict[str, object]],
    coords_cryst_ang: np.ndarray,
    method_line: str = "! B3LYP/G 6-311G(d,p) TightSCF Aim",
) -> None:
    """Write ORCA input using crystal-aligned Cartesian coordinates (in Angstrom)."""
    lines = [
        method_line,
        "# Single-point strictement ceteris paribus avec Multiwfn_Data/urea.txt",
        "# Coordonnees transformees par rotation rigide R_z(-45 deg) + translation",
        "# pour correspondre exactement a urea_gas_in_cell.cif dans NoSpherA2.",
        "",
        "%pal nprocs 1 end",
        "%maxcore 2000",
        "",
        "* xyz 0 1",
    ]
    for atom, (x, y, z) in zip(atoms, coords_cryst_ang, strict=True):
        elem = str(atom["element"])
        lines.append(f"{elem:<2s} {x:15.10f} {y:15.10f} {z:15.10f}")
    lines.append("*")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_shelx_hkl(
    cif_hkl_path: Path,
    output_hkl_path: Path,
    include_origin: bool = True,
) -> int:
    """Convert ``Data_FS/FS expérimentaux.hkl`` (CIF refln loop) to SHELX HKLF4."""
    reflections: list[tuple[int, int, int, float, float]] = []
    in_data = False
    for raw_line in cif_hkl_path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw_line.strip()
        if line.startswith("_refln_F_squared_sigma"):
            in_data = True
            continue
        if not in_data or not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) < 5:
            continue
        try:
            h, k, l = int(parts[0]), int(parts[1]), int(parts[2])
            f2, sig = float(parts[3]), float(parts[4])
        except ValueError:
            continue
        reflections.append((h, k, l, f2, sig))

    if include_origin and not any((h, k, l) == (0, 0, 0) for h, k, l, *_ in reflections):
        reflections.insert(0, (0, 0, 0, 1.0, 0.1))

    lines = [
        f"{h:4d}{k:4d}{l:4d}{min(f2, 99999.99):8.2f}{min(sig, 99999.99):8.2f}"
        for h, k, l, f2, sig in reflections
    ]
    lines.append(f"{0:4d}{0:4d}{0:4d}{0.0:8.2f}{0.0:8.2f}")
    output_hkl_path.parent.mkdir(parents=True, exist_ok=True)
    output_hkl_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return len(reflections)


# Exact Molecule A Cartesian coordinates (in Angstrom) extracted from
# Data_FS/FS Théorique + Phase.out (CRYSTAL14, 148 K, a=b=5.578 Å, c=4.686 Å).
# Bond lengths: C=O = 1.256 Å, C-N = 1.340 Å, N-H1 = 1.006 Å, N-H2 = 0.999 Å.
CRYSTAL14_MOL_A_ANG: tuple[tuple[str, str, tuple[float, float, float]], ...] = (
    ("C1", "C", (0.000, 2.789, 1.538)),
    ("O1", "O", (0.000, 2.789, 2.794)),
    ("N1", "N", (0.807, 3.596, 0.836)),
    ("H1", "H", (1.426, 4.215, 1.331)),
    ("H2", "H", (0.798, 3.587, -0.163)),
    ("N2", "N", (-0.807, 1.982, 0.836)),
    ("H3", "H", (-1.426, 1.363, 1.331)),
    ("H4", "H", (-0.798, 1.991, -0.163)),
)


def prepare_crystal_geometry_files(
    out_dir: Path,
    hkl_src: Path,
    cell_a: float = DEFAULT_CELL_A,
    cell_b: float = DEFAULT_CELL_B,
    cell_c: float = DEFAULT_CELL_C,
) -> tuple[Path, Path, Path]:
    """Generate CIF, ORCA input, and HKL for exact CRYSTAL14 nuclear geometry."""
    coords_ang = np.array([xyz for _, _, xyz in CRYSTAL14_MOL_A_ANG], dtype=float)
    coords_fract = coords_ang / np.array([cell_a, cell_b, cell_c], dtype=float)
    atoms_list = [
        {"element": elem, "index": idx + 1}
        for idx, (_, elem, _) in enumerate(CRYSTAL14_MOL_A_ANG)
    ]

    cif_path = out_dir / "nosphera2" / "urea_crystal_geom.cif"
    orca_inp_path = out_dir / "orca" / "urea_crystal_geom.inp"
    hkl_path = out_dir / "nosphera2" / "urea_ref.hkl"

    write_cif(cif_path, coords_fract, cell_a=cell_a, cell_b=cell_b, cell_c=cell_c)
    write_orca_aligned_input(
        orca_inp_path,
        atoms_list,
        coords_ang,
        method_line="! B3LYP/G 6-311G(d,p) TightSCF Aim",
    )
    if not hkl_path.exists():
        write_shelx_hkl(hkl_src, hkl_path, include_origin=True)
    return cif_path, orca_inp_path, hkl_path


def main() -> None:
    repo_root = Path(__file__).resolve().parent.parent
    wfn_path = repo_root / "Multiwfn_Data" / "urea.txt"
    hkl_src = repo_root / "Data_FS" / "FS expérimentaux.hkl"
    out_dir = repo_root / "Benchmark_ORCA"

    atoms = read_wfn_nuclei(wfn_path)
    rotation, translation, coords_cryst_ang, coords_fract = (
        rigid_transform_mol_to_crystal(atoms)
    )

    cif_path = out_dir / "nosphera2" / "urea_gas_in_cell.cif"
    hkl_path = out_dir / "nosphera2" / "urea_ref.hkl"
    orca_inp_path = out_dir / "orca" / "urea_b3lyp_g_aligned.inp"
    meta_path = out_dir / "transform_meta.json"

    write_cif(cif_path, coords_fract)
    n_refl = write_shelx_hkl(hkl_src, hkl_path, include_origin=True)
    write_orca_aligned_input(orca_inp_path, atoms, coords_cryst_ang)
    cryst_cif, cryst_inp, _ = prepare_crystal_geometry_files(out_dir, hkl_src)

    meta = {
        "cell_angstrom": [DEFAULT_CELL_A, DEFAULT_CELL_B, DEFAULT_CELL_C],
        "carbon_fract_z": DEFAULT_CARBON_FRACT_Z,
        "rotation_mol_to_crystal": rotation.tolist(),
        "translation_angstrom": translation.tolist(),
        "atom_mapping_wfn_to_cif": {
            "C1": "C1",
            "O2": "O1",
            "N3": "N1",
            "H4": "H1",
            "H5": "H2",
            "N6": "N1 (sym: 1/2-y, 1/2-x, z)",
            "H7": "H2 (sym: 1/2-y, 1/2-x, z)",
            "H8": "H1 (sym: 1/2-y, 1/2-x, z)",
        },
        "n_reflections_hkl": n_refl,
    }
    meta_path.write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(
        f"Wrote {cif_path}, {cryst_cif}, {hkl_path} ({n_refl} reflections), "
        f"{orca_inp_path}, {cryst_inp}"
    )


if __name__ == "__main__":
    main()
