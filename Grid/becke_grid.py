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

<<<<<<< HEAD
#à choisrir pour ce code : la molécule (les centres), l'ordre Lebedev ainsi que le nombre de points radiaux
def generate_grid(radial_lenght, centers_coordinates, ordre_choisi, r_m=0.5, units='bohr'):
=======

BOHR_TO_ANGSTROM = 0.5291772108
ANGSTROM_TO_BOHR = 1.8897259886

BRAGG_RADII = radii.BRAGG #elles sont en BOHR
rm = {charges : 0.5*BRAGG_RADII[charges] for charges in range(119)}
#test
rm[1] = 2*rm[1]
print(rm[6])

    
def generate_grid(radial_lenght, centers_coordinates, ordre_choisi, units='bohr'):
>>>>>>> integration
    """
    Returns a multicenters 3D grid, in Angstrom, of shape (N_atoms, N_points, 3).
    Arguments : 
    - number_radial_points : number of radial points
    - centers_coordinates : dictionnary of coordinates of the centers (N x 3) with the nature of the atom ex : {'O' : (0,0,0); ...}
    - ordre_choisi : order of the Lebedev grid
    - charge_atom : list that contains the charge of each atom so they can be differanciated
    """
<<<<<<< HEAD
    #conversion Bohr - Angström
    BOHR_TO_ANGSTROM = 0.5291772108

    # On va chercher les poids de Lebedev
=======


    
    # Loading lebedev data
>>>>>>> integration
    directory_script = Path(__file__).parent
    file_name = f"lebedev_{ordre_choisi}.txt"
    path_complete = directory_script / file_name
    # on distingue le cas où l'ordre de Lebedev n'existe pas
    try:
        lebedev_data_array = np.loadtxt(path_complete)
    except FileNotFoundError:
        print(f"Erreur : Le fichier {file_name} est introuvable.")
        return None
    #on récupère les angles de Lebedev (theta et phi) et on obtient des listes
    phi = lebedev_data_array[:, 0]*np.pi/180
    theta = lebedev_data_array[:, 1]*np.pi/180

<<<<<<< HEAD
    # création des r_i pour la grille radiale 
    i_range = np.arange(1, radial_lenght+1)
    x_i = np.cos(np.pi * i_range / (radial_lenght + 1))
    r_i = r_m * (1 + x_i) / (1 - x_i)


    # On crée 3 tableaux pour avoir les X,Y,Z sur la sphère unité
=======
    phi = lebedev_data_array[:, 0]*np.pi/180
    theta = lebedev_data_array[:, 1]*np.pi/180

    # Generating radial points (Gauss-Chebyshev type)
    i_range = np.arange(1, radial_lenght+1)
    x_i = np.cos(np.pi * i_range / (radial_lenght + 1))
    r_i = {}
    for el in centers_coordinates.keys():
        r_i[el] = rm[charge(el)] * (1 + x_i) / (1 - x_i)
    #r_i est un dictionnaire qui à chaque atome (clé) associe une liste de points 
    
    
>>>>>>> integration
    X_unit = np.sin(theta) * np.cos(phi)
    Y_unit = np.sin(theta) * np.sin(phi)
    Z_unit = np.cos(theta)

<<<<<<< HEAD
    # On obtient tous les points X,Y,Z possible en combinant distances et angles
    X_rel = (r_i[:, np.newaxis] * X_unit[np.newaxis, :]).ravel()
    Y_rel = (r_i[:, np.newaxis] * Y_unit[np.newaxis, :]).ravel()
    Z_rel = (r_i[:, np.newaxis] * Z_unit[np.newaxis, :]).ravel()
    
    #on flatten chaque matrice de taille MxN pour obtenir une matrice de taille (MN,3) (on superopose les lignes)
    
    grille_relative = np.column_stack((X_rel, Y_rel, Z_rel))

    # on stocke les centres atomiques dans des tableaux dans une matrice (A,3) où A est le nombre d'atomes
    coords_matrice = np.array(centers_coordinates)
    #distinction si unité en Bohr 
    if units == 'bohr':
        coords_matrice = coords_matrice * BOHR_TO_ANGSTROM

    # On génère un tableau final : 
    #grille relative --> devient (1,P,3)
    #coords_matrice devient (A,1,3)
    #on optient un tenseur (A,P,3)
    #cart_array[0]=(P,3) centrée sur le premier atome, etc.... 
    cart_array = grille_relative[np.newaxis, :, :] + coords_matrice[:, np.newaxis, :]
    
=======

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

>>>>>>> integration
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
<<<<<<< HEAD
    """
    Export the grid points to a file in a format compatible with Multiwfn, in bohr
    Arguments:
    - cart_array : array of shape (N_atoms, N_points, 3) in Angstrom
    - output_path : path to the output file
    - centers_bohr : list of coordinates of the centers in Bohr
    - r_cutoff : distance max en Bohr à partir de l'atome le plus proche
    """
    ANGSTROM_TO_BOHR = 1.8897259886
    #on flatten la matrice cart_array pour avoir une matrice (N_Atoms*N_points)
    all_points = cart_array.reshape(-1, 3) * ANGSTROM_TO_BOHR
    centers = np.array(centers_bohr)  # (N_atoms, 3) en Bohr

    #on cherche à avoir la distance entre le point p et le numéro atomique a dist[p,a]
    dists = np.linalg.norm(
        all_points[:, np.newaxis, :] - centers[np.newaxis, :, :],
        axis=2
    )  # shape (N_points, N_atoms)
    #on cherche l'atome le plus proche de chaque point p
    min_dist = dists.min(axis=1)
    #on instaure un cutoff (si un point est trop lointain de son atome le plus proche, on l'élimine )
    mask = min_dist <= r_cutoff
    #on applique le filtre 
    filtered = all_points[mask]

=======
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
>>>>>>> integration
    print(f"Points avant cutoff : {len(all_points)}, après : {len(filtered)}")
    #on l'écrit en fichier multiwfn
    with open(output_path, 'w') as f:
        f.write(f"{len(filtered)}\n")
        for x, y, z in filtered:
            f.write(f"{x:20.10f}  {y:20.10f}  {z:20.10f}\n")

<<<<<<< HEAD
def plot_grid_tenser(cart_array):
    """
    Affiche la grille 3D générée autour d'un seul point.
    """
    if cart_array is None:
        return

    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(111, projection='3d')
    
    n_atomes = cart_array.shape[0]
    couleurs = ['b', 'r', 'g', 'c', 'm', 'y']
        
    for i in range(n_atomes):
        ax.scatter(
            cart_array[i, :, 0], 
            cart_array[i, :, 1], 
            cart_array[i, :, 2], 
            c=couleurs[i % len(couleurs)], 
            marker='.', s=2, alpha=0.3, 
            label=f'Atome {i}'
        )
    
    ax.set_xlabel('X (Å)')
    ax.set_ylabel('Y (Å)')
    ax.set_zlabel('Z (Å)')
    ax.set_title("Grille de points multicentrique")
    ax.legend() 
    plt.show()



def plot_multicenter_grid(cart_array, centers_bohr):
    """
        Génère la grille "finale", avec la molécule totale.
    """
    ANGSTROM_TO_BOHR = 1.8897259886
    n_atoms = cart_array.shape[0]
    
    fig = plt.figure(figsize=(12, 9))
    ax = fig.add_subplot(111, projection='3d')
    
    # On choisit une palette de couleurs (tab10, jet, viridis, etc.)
    colors = plt.cm.get_cmap('tab10', n_atoms)
    
    # Conversion globale pour le calcul des limites (plus simple)
    grid_bohr = cart_array * ANGSTROM_TO_BOHR
    centers = np.array(centers_bohr)

    # Boucle sur chaque atome
    for i in range(n_atoms):
        atom_points = grid_bohr[i]  # Forme (N_points, 3)
        atom_color = colors(i)
        
        # Affichage de la grille de l'atome i
        # Note : stride [::10] recommandé si c'est trop lent
        ax.scatter(atom_points[:, 0], atom_points[:, 1], atom_points[:, 2], 
                   s=1, alpha=0.2, color=atom_color, label=f'Grille Atome {i}')
        
        # Affichage du centre correspondant
        ax.scatter(centers[i, 0], centers[i, 1], centers[i, 2], 
                   s=150, color=atom_color, marker='o', edgecolors='black', linewidth=2)

    # --- Gestion de l'échelle et des limites ---
    # On calcule les limites sur l'ensemble de la grille
    mins = grid_bohr.min(axis=(0, 1))
    maxs = grid_bohr.max(axis=(0, 1))
    mid_points = (maxs + mins) * 0.5
    max_range = (maxs - mins).max() / 2.0

    ax.set_xlim(mid_points[0] - max_range, mid_points[0] + max_range)
    ax.set_ylim(mid_points[1] - max_range, mid_points[1] + max_range)
    ax.set_zlim(mid_points[2] - max_range, mid_points[2] + max_range)

    ax.set_xlabel('X (Bohr)')
    ax.set_ylabel('Y (Bohr)')
    ax.set_zlabel('Z (Bohr)')
    ax.set_title(f'Grille multicentrique colorée par atome ({n_atoms} centres)')
    
    # On n'affiche la légende que si on n'a pas trop d'atomes
    if n_atoms <= 10:
        ax.legend()
        
    plt.show()
=======









>>>>>>> integration

#on affiche la grille

# 1. Définir les coordonnées des centres atomiques (ici en Bohr)
coordonnees_atomes = [
    [0.0, 0.0, 0.0], 
    [0.0, 0.0, 1.4] # Centre de l'atome 1
]

# 2. Paramètres de la grille
nombre_points_radiaux = 10  # radial_lenght : nombre de couches concentriques
ordre_lebedev = 15          # ordre_choisi : doit correspondre à un fichier "lebedev_14.txt" que tu possèdes

# 3. Génération de la grille (le tenseur 3D)
tab = generate_grid(
    radial_lenght=nombre_points_radiaux, 
    centers_coordinates=coordonnees_atomes, 
    ordre_choisi=ordre_lebedev
)

# 4. Affichage de la grille
# On vérifie que le fichier Lebedev a bien été trouvé et que "tab" n'est pas None
if tab is not None:
    plot_multicenter_grid(cart_array=tab, centers_bohr=coordonnees_atomes)