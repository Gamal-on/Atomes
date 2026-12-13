#représenter l'espace en 3D
#convertir les points en cartésien
#coords est une liste qui représente les coordonnées du centre de chaque atom (il y en a N)
import numpy as np
import matplotlib.pyplot as plt 
from mpl_toolkits.mplot3d import Axes3D
from pathlib import Path


def lebedev(lebedev_order: int) -> tuple[np.ndarray, np.ndarray]:
    """Directions unitaires (n_ang, 3) et poids de Lebedev, de somme 4 pi."""
    path = Path(__file__).parent / f"lebedev_{lebedev_order}.txt"
    if not path.exists():
        raise FileNotFoundError(f"Le fichier {path.name} est introuvable.")
    phi, theta, w = np.loadtxt(path).T
    phi, theta = np.radians(phi), np.radians(theta)
    directions = np.column_stack((
        np.sin(theta) * np.cos(phi),
        np.sin(theta) * np.sin(phi),
        np.cos(theta),
    ))
    return directions, 4 * np.pi * w


def gauss_chebyshev(n: int) -> tuple[np.ndarray, np.ndarray]:
    """Points x_i et poids w_i de Gauss-Tchebychev (2e espece) sur [-1, 1]."""
    theta = np.pi * np.arange(1, n + 1) / (n + 1)
    return np.cos(theta), np.pi / (n + 1) * np.sin(theta)


def radial_grid(n_radial: int, r_m: float) -> tuple[np.ndarray, np.ndarray]:
    """Rayons r_i = r_m (1+x_i)/(1-x_i) et poids w_i, facteur r^2 inclus."""
    x, w = gauss_chebyshev(n_radial)
    r = r_m * (1 + x) / (1 - x)
    return r, w * 2 * r_m / (1 - x) ** 2 * r**2


def generate_grid(
    atom_dict: dict[int, dict],
    r_m: dict[str, float],
    n_radial: dict[str, int],
    lebedev_order: int,
) -> tuple[dict[int, np.ndarray], np.ndarray, np.ndarray]:
    """Grille multicentrique (bohr) et poids radial x angulaire de chaque point.

    r_m, n_radial : par élément. Retourne cart_array {atom_num: (n_points_atome, 3)},
    la grille (N, 3) et ses poids (N,).
    Point k d'un atome : couche k // n_ang, direction k % n_ang.
    """
    directions, w_ang = lebedev(lebedev_order)
    cart_array, weights = {}, []
    for atom_num, atom in atom_dict.items():
        element = atom['element']
        r, w_rad = radial_grid(n_radial[element], r_m[element])
        shells = r[:, None, None] * directions[None, :, :]
        center = np.asarray(atom['center'], dtype=float)
        cart_array[atom_num] = shells.reshape(-1, 3) + center
        weights.append(np.outer(w_rad, w_ang).ravel())
    grid = np.concatenate(list(cart_array.values()))
    return cart_array, grid, np.concatenate(weights)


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
    from parameters.constants import ANGSTROM_TO_BOHR
    from parameters.grid import R_M

    atom_dict_h2o = {
        1: {'element': 'O', 'Z': 8.0, 'center': np.array([0.0,  0.000, 0.000]) * ANGSTROM_TO_BOHR},
        2: {'element': 'H', 'Z': 1.0, 'center': np.array([0.0,  0.757, 0.587]) * ANGSTROM_TO_BOHR},
        3: {'element': 'H', 'Z': 1.0, 'center': np.array([0.0, -0.757, 0.587]) * ANGSTROM_TO_BOHR},
    }

    n_rad, n_ang = 10, 974
    n_radial_h2o = {'O': n_rad, 'H': n_rad}
    cart_array, grid, _ = generate_grid(atom_dict_h2o, R_M, n_radial_h2o, 53)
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













