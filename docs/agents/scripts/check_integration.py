"""Vérifie l'intégration et les facteurs de diffusion sur des densités analytiques.

Lancer depuis la racine : python -m docs.agents.scripts.check_integration
"""

import numpy as np

from becke_grid.becke_grid import generate_grid
from diffusion_factors.calcul import form_factor, total_weights
from extract_parameters.extract_centers_atoms import extract_centers_atoms
from parameters.grid import (
    BECKE_N_ITER,
    BRAGG_SLATER_RADII_ANGSTROM,
    LEBEDEV_ORDER,
    R_M,
)

N_RADIAL_VALUES = (19, 25, 40, 80)
Q_NORMS = np.array([0.0, 1.0, 2.0, 4.0, 8.0])
Q_DIRECTION = np.array([0.6, 0.8, 0.0])
HYDROGEN = 4


def urea_weights(n_radial: int) -> tuple[dict, np.ndarray, np.ndarray]:
    """atom_dict, grille et poids totaux de l'urée avec n_radial couches pour tous."""
    centers, atom_dict = extract_centers_atoms("multiwfn_data/urea.txt")
    elements = [a['element'] for a in atom_dict.values()]
    radii = np.array([BRAGG_SLATER_RADII_ANGSTROM[e] for e in elements])
    n_radial_all = dict.fromkeys(R_M, n_radial)
    cart_array, grid, w_quad = generate_grid(
        atom_dict, R_M, n_radial_all, LEBEDEV_ORDER
    )
    weights = total_weights(cart_array, w_quad, centers, radii, BECKE_N_ITER)
    return atom_dict, grid, weights


def slater_density(grid: np.ndarray, atom_dict: dict) -> np.ndarray:
    """Somme d'exponentielles (Z^3/8pi) exp(-Z r), de charge Z sur chaque noyau."""
    rho = np.zeros(len(grid))
    for atom in atom_dict.values():
        z = atom['Z']
        r = np.linalg.norm(grid - atom['center'], axis=1)
        rho += z * z**3 / (8 * np.pi) * np.exp(-z * r)
    return rho


def hydrogen_form_factor(
    grid: np.ndarray, weights: np.ndarray, center: np.ndarray
) -> np.ndarray:
    """f(q) numérique d'une densité 1s exp(-2r)/pi centrée sur center."""
    rho = np.exp(-2 * np.linalg.norm(grid - center, axis=1)) / np.pi
    return form_factor(rho, center, grid, weights, Q_NORMS[:, None] * Q_DIRECTION)


def main() -> None:
    exact = 16 / (4 + Q_NORMS**2) ** 2
    print(f"f exact (H 1s), q = {Q_NORMS} bohr^-1 : {np.round(exact, 5)}")
    for n_radial in N_RADIAL_VALUES:
        atom_dict, grid, weights = urea_weights(n_radial)
        n_electrons = sum(a['Z'] for a in atom_dict.values())
        charge = weights @ slater_density(grid, atom_dict)
        f = hydrogen_form_factor(grid, weights, atom_dict[HYDROGEN]['center'])
        print(
            f"n_radial={n_radial:3d}  charge {charge:.7f} / {n_electrons:.0f}"
            f" (écart rel {abs(charge - n_electrons) / n_electrons:.1e})"
            f"  Re f {np.round(f.real, 5)}  |Im f| max {np.abs(f.imag).max():.0e}"
        )


if __name__ == "__main__":
    main()
