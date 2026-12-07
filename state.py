from dataclasses import dataclass, field
import numpy as np

# On fait que lire le state, jamais autre chose !!!


@dataclass
class ProjectState:
    centers: np.ndarray | None = None
    atom_dict: dict = field(default_factory=dict)
    promolecule_density: np.ndarray | None = None
    grid_points: np.ndarray | None = None
    grid_weights: np.ndarray | None = None
    rho_mol: np.ndarray | None = None
    structure_factors_static: dict = field(default_factory=dict)
    structure_factors_dynamic: dict = field(default_factory=dict)
    residual_density_grid: np.ndarray | None = None
