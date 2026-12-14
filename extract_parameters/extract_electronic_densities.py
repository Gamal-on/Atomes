from pathlib import Path

import numpy as np


def load_electronic_density(filepath: str | Path, atom_dict: dict) -> dict:
    with open(filepath, 'r') as f:
        header = f.readline().split()

    name, number = header[0], int(header[1])

    # Vérification de cohérence
    assert number in atom_dict and atom_dict[number]['element'] == name, (
        f"Atome ({name}, {number}) incohérent avec atom_dict"
    )

    # Data
    # Only the density column is kept: the grid points are the same for every atom
    atom_dict[number]['rho'] = np.loadtxt(filepath, skiprows=1, usecols=3)

    return atom_dict