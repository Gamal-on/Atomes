#représenter l'espace en 3D
#convertir les points en cartésien
#coords est une liste qui représente les coordonnées du centre de chaque atom (il y en a N)
#installer pyscf !
import numpy as np
import matplotlib.pyplot as plt 
from mpl_toolkits.mplot3d import Axes3D
from pathlib import Path
from pyscf.data import radii
from pyscf.data.elements import charge as elements_proton
from pyscf.data.elements import _std_symbol_without_ghost
from pyscf import __config__
from pyscf.data.elements import charge


BOHR_TO_ANGSTROM = 0.5291772108
ANGSTROM_TO_BOHR = 1.8897259886

BRAGG_RADII = radii.BRAGG #elles sont en BOHR
rm = {charges : 0.5*BRAGG_RADII[charges] for charges in range(119)}
#test #rm[1] = 2*rm[1]


def generate_grid(atom_dict, n_radial, lebedev_order):
    """
    Generates the multicenter grid: one atomic grid (Gauss-Chebyshev x Lebedev) per atom.

    Arguments :
    - atom_dict     : {atom_num: {'element': str, 'Z': float, 'center': (3,) array in bohr, ...}}
    - n_radial      : number of radial points per atom
    - lebedev_order : order of the Lebedev grid (a file lebedev_{order}.txt must exist)

    Returns :
    - cart_array : {atom_num: (n_radial * n_ang, 3) array}, the points of each atom, in bohr.
                   Points are ordered shell by shell: index k = i_rad * n_ang + j_ang.
    - grid       : (N_atoms * n_radial * n_ang, 3) array, the full grid in bohr:
                   the atomic grids stacked in the order of atom_dict.
    """

    # Loading Lebedev data: columns phi, theta (in degrees), weight
    path_complete = Path(__file__).parent / f"lebedev_{lebedev_order}.txt"
    if not path_complete.exists():
        raise FileNotFoundError(f"Le fichier {path_complete.name} est introuvable.")
    lebedev_data_array = np.loadtxt(path_complete)

    phi = lebedev_data_array[:, 0] * np.pi / 180
    theta = lebedev_data_array[:, 1] * np.pi / 180

    # Directions on the unit sphere
    unit_sphere = np.column_stack((
        np.sin(theta) * np.cos(phi),
        np.sin(theta) * np.sin(phi),
        np.cos(theta),
    ))   # (n_ang, 3)

    # Gauss-Chebyshev (second kind) abscissas in [-1, 1]
    i_range = np.arange(1, n_radial + 1)
    x_i = np.cos(np.pi * i_range / (n_radial + 1))

    cart_array = {}
    for atom_num, atom in atom_dict.items():
        # Radial points, mapped to [0, inf[ with the r_m of this element (Becke eq. 25)
        r_i = rm[int(atom['Z'])] * (1 + x_i) / (1 - x_i)                       # (n_radial,)

        # Every radius combined with every direction, then flattened
        relative = (r_i[:, None, None] * unit_sphere[None, :, :]).reshape(-1, 3)  # (n_radial * n_ang, 3)

        # Centered on the nucleus
        cart_array[atom_num] = relative + np.asarray(atom['center'], dtype=float)

    grid = np.concatenate(list(cart_array.values()))

    return cart_array, grid


def export_grid_for_multiwfn(grid, output_path):
    """
    Writes the full grid in the format read by Multiwfn: the number of points, then one line x y z per point.

    Arguments :
    - grid        : (N_points, 3) array in bohr, as returned by generate_grid
    - output_path : path of the file to write

    Every point is written, in the same order as grid: the k-th value computed by Multiwfn
    then corresponds to the k-th point of grid. No point must be removed here.
    """
    grid = np.asarray(grid, dtype=float)
    np.savetxt(output_path, grid, fmt="%20.10f", delimiter="  ", header=str(len(grid)), comments="")



### TEST - H2O : run this file directly (python becke_grid/becke_grid.py) ###
if __name__ == "__main__":
    atom_dict_h2o = {
        1: {'element': 'O', 'Z': 8.0, 'center': np.array([0.0,  0.000, 0.000]) * ANGSTROM_TO_BOHR},
        2: {'element': 'H', 'Z': 1.0, 'center': np.array([0.0,  0.757, 0.587]) * ANGSTROM_TO_BOHR},
        3: {'element': 'H', 'Z': 1.0, 'center': np.array([0.0, -0.757, 0.587]) * ANGSTROM_TO_BOHR},
    }

    n_rad, n_ang = 10, 974
    cart_array, grid = generate_grid(atom_dict_h2o, n_rad, 53)
    print("grille complète :", grid.shape)

    rayon_min, rayon_max = 0.3, 6.0   # bohr : zone qui t'intéresse
    pas = 4                           # une sphère sur 4

    fig = plt.figure()
    ax = fig.add_subplot(projection='3d')
    couleurs = {'O': 'red', 'H': 'blue'}

    for atom_num, points in cart_array.items():
        shells = points.reshape(n_rad, n_ang, 3)
        centre = atom_dict_h2o[atom_num]['center']
        r = np.linalg.norm(shells[:, 0, :] - centre, axis=1)    # rayon de chaque sphère
        garde = np.where((r > rayon_min) & (r < rayon_max))[0][::pas]
        p = shells[garde].reshape(-1, 3)
        ax.scatter(p[:, 0], p[:, 1], p[:, 2], s=2, c=couleurs[atom_dict_h2o[atom_num]['element']])

    ax.set_xlim(-6, 6); ax.set_ylim(-6, 6); ax.set_zlim(-6, 6)
    ax.set_box_aspect((1, 1, 1))
    plt.show()













