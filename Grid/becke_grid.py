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
#test
rm[1] = 2*rm[1]
print(rm[6])

    
def generate_grid(radial_lenght, centers_coordinates, ordre_choisi, units='bohr'):
    """
    Returns a multicenters 3D grid, in Angstrom, of shape (N_atoms, N_points, 3).
    Arguments : 
    - number_radial_points : number of radial points
    - centers_coordinates : dictionnary of coordinates of the centers (N x 3) with the nature of the atom ex : {'O' : (0,0,0); ...}
    - ordre_choisi : order of the Lebedev grid
    - charge_atom : list that contains the charge of each atom so they can be differanciated
    """


    
    # Loading lebedev data
    directory_script = Path(__file__).parent
    file_name = f"lebedev_{ordre_choisi}.txt"
    path_complete = directory_script / file_name

    try:
        lebedev_data_array = np.loadtxt(path_complete)
    except FileNotFoundError:
        print(f"Erreur : Le fichier {file_name} est introuvable.")
        return None

    phi = lebedev_data_array[:, 0]*np.pi/180
    theta = lebedev_data_array[:, 1]*np.pi/180

    # Generating radial points (Gauss-Chebyshev type)
    i_range = np.arange(1, radial_lenght+1)
    x_i = np.cos(np.pi * i_range / (radial_lenght + 1))
    r_i = {}
    for el in centers_coordinates.keys():
        r_i[el] = rm[charge(el)] * (1 + x_i) / (1 - x_i)
    #r_i est un dictionnaire qui à chaque atome (clé) associe une liste de points 
    
    
    X_unit = np.sin(theta) * np.cos(phi)
    Y_unit = np.sin(theta) * np.sin(phi)
    Z_unit = np.cos(theta)


    # Cartesian coordinates on the unit sphere
    unit_sphere = np.column_stack((X_unit, Y_unit, Z_unit))   # (N_ang, 3)

    grille_relative = {}
    for el in centers_coordinates.keys():
        grille_relative[el] = (r_i[el][:, None, None] * unit_sphere[None, :, :]).reshape(-1, 3)
        

    cart_array = {}
    for el, positions in centers_coordinates.items():
        pos = np.atleast_2d(np.array(positions, dtype=float))   # (N_el, 3)

        if units == 'bohr':
            pos = pos * BOHR_TO_ANGSTROM

        # grille relative en Å (r_i est en bohr, car rm l'est)
        rel = grille_relative[el] * BOHR_TO_ANGSTROM            # (N_points, 3)

        cart_array[el] = rel[np.newaxis, :, :] + pos[:, np.newaxis, :]
        # forme : {'element' : (N_el, N_points, 3)}

    return cart_array
#cart_array est un dictionnaire qui a 3 axes : axe 0 : nombre d'atomes par élément, axe 1 : indice du point considéré : axe 3 : coordonnées de ce point

### TEST 1 - OXYGENE ###
#test avec l'oxygène
"""
cart_array = generate_grid(50, {'O': (0, 0, 0)}, 53, units='bohr')

p = cart_array['O'].reshape(-1, 3)
print(p.shape)    # (48700, 3)

fig = plt.figure()
ax = fig.add_subplot(projection='3d')
ax.scatter(p[::, 0], p[::, 1], p[::, 2], s=1)
plt.show()"""

### TEST 2 - H2O en respectant la symétrie des groupes de Lebdev###
centers = {
    'O': [(0.0, 0.0, 0.0)],
    'H': [(0.0,  0.757, 0.587),
          (0.0, -0.757, 0.587)],
}

n_rad, n_ang = 10, 974
cart_array = generate_grid(n_rad, centers, 53, units='angstrom')
rayon_min, rayon_max = 0.15, 3.0   # Å : zone qui t'intéresse
pas = 4                            # une sphère sur 4

fig = plt.figure()
ax = fig.add_subplot(projection='3d')
couleurs = {'O': 'red', 'H': 'blue'}

for el, arr in cart_array.items():
    for atom in arr:
        shells = atom.reshape(n_rad, n_ang, 3)
        centre = shells[0].mean(axis=0)
        r = np.linalg.norm(shells[:, 0, :] - centre, axis=1)    # rayon de chaque sphère
        garde = np.where((r > rayon_min) & (r < rayon_max))[0][::pas]
        p = shells[garde].reshape(-1, 3)
        ax.scatter(p[:, 0], p[:, 1], p[:, 2], s=2, c=couleurs[el])

ax.set_xlim(-3, 3); ax.set_ylim(-3, 3); ax.set_zlim(-3, 3)
ax.set_box_aspect((1, 1, 1))
plt.show()



def export_grid_for_multiwfn(cart_array, output_path, centers_bohr, r_cutoff=50.0):
    #modification
    all_points = np.concatenate(
        [arr.reshape(-1, 3) for arr in cart_array.values()]
    ) * ANGSTROM_TO_BOHR
    centers = np.asarray(centers_bohr, dtype=float)

    dists = np.linalg.norm(
        all_points[:, np.newaxis, :] - centers[np.newaxis, :, :], axis=2
    )
    min_dist = dists.min(axis=1)

    filtered = all_points[min_dist <= r_cutoff]
    print(f"Points avant cutoff : {len(all_points)}, après : {len(filtered)}")

    with open(output_path, 'w') as f:
        f.write(f"{len(filtered)}\n")
        for x, y, z in filtered:
            f.write(f"{x:20.10f}  {y:20.10f}  {z:20.10f}\n")












