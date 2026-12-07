"""Shared state of the project.

Only main.py writes into the state: the other modules receive plain arrays/dicts
and return their results, they never import or modify the state themselves.

Units: atomic units, as in Multiwfn (lengths in bohr, densities in e/bohr^3).
"""

from dataclasses import dataclass, field

import numpy as np


@dataclass
class Grid:
    """Multicenter grid on which every density of the project is evaluated.

    points        : (N_points, 3) cartesian coordinates, in bohr: the atomic grids
                    stacked in the order of atom_dict. The k-th density value
                    computed by Multiwfn corresponds to points[k].
    cart_array    : {atom_num: (n_radial * n_ang, 3)} the points of each atomic grid, in bohr.
                    np.concatenate(list(cart_array.values())) gives points.
    n_radial      : number of radial shells per atom (Gauss-Chebyshev).
    lebedev_order : order of the Lebedev angular grid.
    weights       : (N_points,) integration weights (radial x angular x Becke),
                    needed to integrate quantities over the grid.
    """

    points: np.ndarray
    cart_array: dict[int, np.ndarray] = field(default_factory=dict)
    n_radial: int | None = None
    lebedev_order: int | None = None
    weights: np.ndarray | None = None

    @property
    def n_points(self) -> int:
        return len(self.points)


@dataclass
class ProjectState:
    """Everything computed along the pipeline.

    grid                      : the common grid (see Grid).
    centers                   : (N_atoms, 3) nuclear positions in bohr, ordered by atom number.
    atom_dict                 : per-atom data, keyed by atom number (1, 2, ...):
                                {'element': str, 'Z': float, 'center': (3,) array,
                                 'rho': (N_points,) isolated atomic density,
                                 'hirshfeld_weight': (N_points,) array,
                                 'rho_weighted': (N_points,) array,
                                 'f_j': {(h, k, l): complex}, ...}
    molecular_density         : (N_points,) electron density of the molecule.
    promolecule_density       : (N_points,) sum of the isolated atomic densities.
    structure_factors_static  : {(h, k, l): complex} at T = 0 K.
    structure_factors_dynamic : {(h, k, l): complex} with Debye-Waller factors.
    residual_density_grid     : (Nx, Ny, Nz) 3D residual density map in e/Angstrom^3.
    """

    grid: Grid | None = None
    centers: np.ndarray | None = None
    atom_dict: dict[int, dict] = field(default_factory=dict)
    molecular_density: np.ndarray | None = None
    promolecule_density: np.ndarray | None = None
    structure_factors_static: dict = field(default_factory=dict)
    structure_factors_dynamic: dict = field(default_factory=dict)
    residual_density_grid: np.ndarray | None = None
