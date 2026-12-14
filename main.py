from pathlib import Path

import numpy as np

from extract_parameters.extract_promolecule_density import load_density_promolecule
from state import Grid, ProjectState, QGrid
from extract_parameters.extract_centers_atoms import extract_centers_atoms
from becke_grid.becke_grid import generate_grid
from parameters.grid import (
    BECKE_N_ITER,
    BRAGG_SLATER_RADII_ANGSTROM,
    LEBEDEV_ORDER,
    N_RADIAL,
    R_M,
)
from diffusion_factors.calcul import form_factor_spherical, total_weights
from parameters.q_grid import N_Q, Q_MAX
from extract_parameters.extract_electronic_densities import load_electronic_density
from extract_parameters.verify_grid import verify_density_grid
from hirshfeld_partitioning.calcul_weights import hirshfeld_weight
from hirshfeld_partitioning.plot_weights import plot_weight
from hirshfeld_partitioning.calcul_densities import calcul_final_densities

state = ProjectState()

## --- 1. Parsing the information from Multiwfn files ---

# Molecular (centers, number of atom ...) from urea.wfn

state.centers, state.atom_dict = extract_centers_atoms("multiwfn_data/urea.txt")

# Parsing isolated atomic densities: one file per atom in multiwfn_data/Isolated_Densities.
# The atom each file belongs to is read from its header (e.g. "N  3"), so the order does not matter.

for density_file in sorted(Path("multiwfn_data/Isolated_Densities").glob("*.txt")):
    state.atom_dict = load_electronic_density(density_file, state.atom_dict)

# Parsing promolecule density 

state.promolecule_density = load_density_promolecule("multiwfn_data/urea_promolecule_density.txt")


## --- 2. Generating the grid ---

# Grid parameters are in parameters/grid.py. Do not change them unless you regenerate
# the density files with Multiwfn: the densities read above must have been computed
# on this exact grid (exported with becke_grid.becke_grid.export_grid_for_multiwfn).

cart_array, grid, quadrature_weights = generate_grid(
    state.atom_dict, R_M, N_RADIAL, LEBEDEV_ORDER
)
state.grid = Grid(
    points=grid,
    cart_array=cart_array,
    quadrature_weights=quadrature_weights,
    n_radial=N_RADIAL,
    r_m=R_M,
    lebedev_order=LEBEDEV_ORDER,
)

density_files = [
    *sorted(Path("multiwfn_data/Isolated_Densities").glob("*.txt")),
    Path("multiwfn_data/urea_promolecule_density.txt"),
    Path("multiwfn_data/urea_molecular_density.txt"),
]
for density_file in density_files:
    verify_density_grid(density_file, state.grid.points)

# Plotting the grid : run `python -m becke_grid.becke_grid` (test on H2O)



## --- 3. Hirshfeld weights ---

#Calculating weights

state.atom_dict = hirshfeld_weight(state.atom_dict, state.promolecule_density)

# Hirshfeld atomic densities. The molecular density (urea_molecular_density.txt)
# is not loaded yet: the promolecule density is used instead (then rho_weighted = rho).

state.atom_dict = calcul_final_densities(state.atom_dict, state.promolecule_density)

# Plotting Hirshfeld weights : for the  atom number x, enter 

#plot_weight(state.grid.points, state.atom_dict)


## --- 4. Scattering factors ---

# Integration weights W = quadrature x Becke. Any integral over the molecule is then
# state.grid.weights @ values, with values a (N_points,) array on the grid.

radii = np.array(
    [BRAGG_SLATER_RADII_ANGSTROM[atom["element"]] for atom in state.atom_dict.values()]
)
state.grid.becke_n_iter = BECKE_N_ITER
state.grid.weights = total_weights(
    state.grid.cart_array,
    state.grid.quadrature_weights,
    state.centers,
    radii,
    BECKE_N_ITER,
) 

# Number of electrons: Z for each isolated atom, sum of Z for the promolecule

for atom in state.atom_dict.values():
    atom["n_electrons"] = state.grid.weights @ atom["rho"]
state.promolecule_n_electrons = state.grid.weights @ state.promolecule_density

# Spherical scattering factors f_j(|q|) of the Hirshfeld atoms, on the q grid

state.q_grid = QGrid(norms=np.linspace(0.0, Q_MAX, N_Q))
for atom in state.atom_dict.values():
    atom["form_factor"] = form_factor_spherical(
        atom["rho_weighted"],
        atom["center"],
        state.grid.points,
        state.grid.weights,
        state.q_grid.norms,
    )


## --- 5. Debye-Waller factors and structure factors (to do) ---

if __name__ == "__main__":
    print("atom  Z     integral of rho  f(0)")
    for atom_num, atom in state.atom_dict.items():
        print(
            f"{atom['element']}{atom_num:<4}{atom['Z']:<6.0f}"
            f"{atom['n_electrons']:<17.5f}{atom['form_factor'][0]:.5f}"
        )
    total_Z = sum(atom["Z"] for atom in state.atom_dict.values())
    print(f"promolecule: {state.promolecule_n_electrons:.5f} (expected {total_Z:.0f})")
