from pathlib import Path

from extract_parameters.extract_promolecule_density import load_density_promolecule
from state import ProjectState, Grid
from extract_parameters.extract_centers_atoms import extract_centers_atoms
from becke_grid.becke_grid import generate_grid
from parameters.grid import LEBEDEV_ORDER, N_RADIAL, R_M
from extract_parameters.extract_eletronic_densities import load_electronic_density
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
    lebedev_order=LEBEDEV_ORDER,
)

# Plotting the grid : run `python -m becke_grid.becke_grid` (test on H2O)



## --- 3. Hirshfeld weights ---

#Calculating weights

state.atom_dict = hirshfeld_weight(state.atom_dict, state.promolecule_density)
#state.atom_dict = calcul_final_densities(state.atom_dict, )

# Plotting Hirshfeld weights : for the  atom number x, enter 

#plot_weight(state.grid.points, state.atom_dict)