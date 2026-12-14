"""Vérifie que les fichiers Multiwfn ont été calculés sur la grille actuelle.

Lancer depuis la racine : python -m docs.agents.scripts.check_multiwfn_grid
"""

from pathlib import Path

import numpy as np

from becke_grid.becke_grid import generate_grid
from extract_parameters.extract_centers_atoms import extract_centers_atoms
from parameters.grid import LEBEDEV_ORDER, N_RADIAL, R_M

TOLERANCE_BOHR = 1e-5


def density_file_points(path: Path) -> np.ndarray:
    """Coordonnées (bohr) des points d'un fichier de densité Multiwfn."""
    return np.loadtxt(path, skiprows=1, usecols=(0, 1, 2))


def main() -> None:
    _, atom_dict = extract_centers_atoms("multiwfn_data/urea.txt")
    _, grid, _ = generate_grid(atom_dict, R_M, N_RADIAL, LEBEDEV_ORDER)
    data = Path("multiwfn_data")
    files = [data / "urea_promolecule_density.txt"]
    files += sorted((data / "Isolated_Densities").glob("*.txt"))
    for path in files:
        points = density_file_points(path)
        if points.shape != grid.shape:
            print(f"FAUX  {path} : {len(points)} points, grille : {len(grid)}")
            continue
        gap = np.abs(points - grid).max()
        verdict = "OK  " if gap < TOLERANCE_BOHR else "FAUX"
        print(f"{verdict}  {path} : écart max {gap:.2e} bohr")


if __name__ == "__main__":
    main()
