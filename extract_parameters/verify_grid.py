from pathlib import Path

import numpy as np
import pandas as pd


def verify_density_grid(
    filepath: str | Path,
    grid: np.ndarray,
    tol: float = 1e-5,
) -> None:
    """Vérifie que les points (x, y, z) du fichier Multiwfn correspondent à grid."""
    coords = pd.read_csv(
        filepath,
        sep=r"\s+",
        skiprows=1,
        header=None,
        usecols=[0, 1, 2],
    ).to_numpy(dtype=float)
    if coords.shape != grid.shape:
        raise ValueError(
            f"{filepath} : {len(coords)} points au lieu de {len(grid)}."
        )
    gap = float(np.abs(coords - grid).max())
    if gap > tol:
        raise ValueError(
            f"{filepath} : écart max de {gap:.2e} bohr (tolérance {tol:.0e})."
        )
