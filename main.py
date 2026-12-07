from pathlib import Path

from extract_parameters.extract_promolecule_density import load_density_promolecule
from state import ProjectState, Grid
from extract_parameters.extract_centers_atoms import extract_centers_atoms
from becke_grid.becke_grid import generate_grid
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

# Do not change the parameters, unless you are willing to generate new density files with Multiwfn:
# the densities read above must have been computed by Multiwfn on this exact grid
# (exported with becke_grid.becke_grid.export_grid_for_multiwfn(state.grid.points, ...)).

N_RADIAL = 19
LEBEDEV_ORDER = 53

cart_array, grid = generate_grid(state.atom_dict, N_RADIAL, LEBEDEV_ORDER)
state.grid = Grid(points=grid, cart_array=cart_array, n_radial=N_RADIAL, lebedev_order=LEBEDEV_ORDER)

# Plotting the grid : run `python becke_grid/becke_grid.py` (test on H2O)



## --- 3. Hirshfeld weights ---

#Calculating weights

state.atom_dict = hirshfeld_weight(state.atom_dict, state.promolecule_density)
#state.atom_dict = calcul_final_densities(state.atom_dict, )

# Plotting Hirshfeld weights : for the  atom number x, enter 

#plot_weight(state.grid.points, state.atom_dict)