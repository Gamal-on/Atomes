#représenter l'espace en 3D
#convertir les points en cartésien
#coords est une liste qui représente les coordonnées du centre de chaque atom (il y en a N)
#installer pyscf ! (fallback intégré si pyscf n'est pas installé sous Windows)
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

BOHR_TO_ANGSTROM = 0.5291772108
ANGSTROM_TO_BOHR = 1.8897259886

# Slater (1964) Bragg-Slater atomic radii in Angstrom (exact table used by PySCF radii.BRAGG),
# converted to Bohr when pyscf is not installed (e.g. native Windows).
_BRAGG_ANGSTROM_FALLBACK = np.array([
    0.00,  # 0: ghost
    0.35, 0.35,  # H, He
    1.45, 1.05, 0.85, 0.70, 0.65, 0.60, 0.50, 0.38,  # Li..Ne
    1.80, 1.50, 1.25, 1.10, 1.00, 1.00, 1.00, 0.71,  # Na..Ar
    2.20, 1.80, 1.60, 1.40, 1.35, 1.40, 1.40, 1.40, 1.35, 1.35, 1.35, 1.35,  # K..Zn
    1.30, 1.25, 1.15, 1.15, 1.15, 0.88,  # Ga..Kr
    2.35, 2.00, 1.80, 1.55, 1.45, 1.45, 1.35, 1.30, 1.35, 1.40, 1.60, 1.55,  # Rb..Cd
    1.55, 1.45, 1.45, 1.40, 1.40, 1.08,  # In..Xe
    2.60, 2.15, 1.95, 1.85, 1.85, 1.85, 1.85, 1.85, 1.85, 1.80, 1.75, 1.75,  # Cs..Dy
    1.75, 1.75, 1.75, 1.75, 1.75, 1.55, 1.45, 1.35, 1.35, 1.30, 1.35, 1.35,  # Ho..Pt
    1.35, 1.50, 1.90, 1.80, 1.60, 1.90, 1.45, 1.20,  # Au..Rn
    2.60, 2.15, 1.95, 1.80, 1.80, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75,  # Fr..Cf
    1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75,  # Es..Ds
    1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75,  # Rg..Og
], dtype=float)

try:
    from pyscf.data import radii as _pyscf_radii

    BRAGG_RADII = np.asarray(_pyscf_radii.BRAGG, dtype=float)  # en BOHR
except ImportError:
    BRAGG_RADII = _BRAGG_ANGSTROM_FALLBACK * ANGSTROM_TO_BOHR  # en BOHR

rm = {charges: 0.5 * float(BRAGG_RADII[charges]) for charges in range(len(BRAGG_RADII))}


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



### TEST - H2O : run this file directly (python Grid/becke_grid.py) ###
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
