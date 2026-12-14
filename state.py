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
    quadrature_weights : (N_points,) radial x angular weights of each point (r^2 included),
                    from generate_grid.
    n_radial      : number of radial shells, per element (Gauss-Chebyshev).
    r_m           : radial scale r_m per element, in bohr (r = r_m (1+x)/(1-x)).
    lebedev_order : order of the Lebedev angular grid.
    becke_n_iter  : number of iterations k of the Becke polynomial (eq. 20).
    weights       : (N_points,) integration weights (quadrature x Becke), from
                    total_weights: the integral of f is weights @ f(points).
    """

    points: np.ndarray
    cart_array: dict[int, np.ndarray] = field(default_factory=dict)
    quadrature_weights: np.ndarray | None = None
    n_radial: dict[str, int] | None = None
    r_m: dict[str, float] | None = None
    lebedev_order: int | None = None
    becke_n_iter: int | None = None
    weights: np.ndarray | None = None

    @property
    def n_points(self) -> int:
        return len(self.points)


@dataclass
class QGrid:
    """Points of reciprocal space where the scattering factors are computed.

    norms   : (N_q,) |q| in bohr^-1. atom_dict[n]['form_factor'][k] is f_n at norms[k].
    vectors : (N_q, 3) q vectors in bohr^-1, for the reflections (h, k, l) (unused).
    """

    norms: np.ndarray
    vectors: np.ndarray | None = None


@dataclass
class ProjectState:
    """Everything computed along the pipeline.

    grid                : the common grid (see Grid).
    q_grid              : points of reciprocal space (see QGrid).
    centers             : (N_atoms, 3) nuclear positions in bohr, ordered as atom_dict.
    atom_dict           : per-atom data, keyed by atom number (1, 2, ...):
                          {'element': str, 'Z': float, 'center': (3,) array,
                           'rho': (N_points,) isolated atomic density,
                           'hirshfeld_weight': (N_points,) array,
                           'rho_weighted': (N_points,) Hirshfeld atomic density,
                           'n_electrons': float, integral of rho (should be Z),
                           'form_factor': (N_q,) spherical scattering factor,
                           f(|q|) on q_grid.norms}
    molecular_density   : (N_points,) electron density of the molecule
                          (not available yet: the promolecule density is used).
    promolecule_density : (N_points,) sum of the isolated atomic densities.
    promolecule_n_electrons : integral of promolecule_density (should be the sum of Z).
    """

    grid: Grid | None = None
    q_grid: QGrid | None = None
    centers: np.ndarray | None = None
    atom_dict: dict[int, dict] = field(default_factory=dict)
    molecular_density: np.ndarray | None = None
    promolecule_density: np.ndarray | None = None
    promolecule_n_electrons: float | None = None
