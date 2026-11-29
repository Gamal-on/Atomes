#Importations (modules, becke_grid, poids_hirshfield)
import numpy as np 
import sys
import matplotlib.pyplot as plt 
from mpl_toolkits.mplot3d import Axes3D
from pathlib import Path
from pyscf.data import radii
from pyscf.data.elements import charge as elements_proton
from pyscf.data.elements import _std_symbol_without_ghost
from pyscf import __config__
from pyscf.data.elements import charge

from pathlib import Path

# Importer les codes nécessaires de becke_grid 
atomes_dir = Path(__file__).resolve().parent.parent
if str(atomes_dir) not in sys.path:
    sys.path.append(str(atomes_dir))

from Grid.becke_grid import generate_grid

#générer les points de la grille
points_grilles = generate_grid(radial_lenght, centers_coordinates, ordre_choisi, units='bohr') #ne pas oublier de définir les entrées
#en sortie, un dictionnaire avec des arrays pour chaque atome 

#je note ici les entrées dont je vais avoir besoin pour éxecuter le code 
radial_lenght, center_coordinates, ordre_choisi, 

#calculer les poids de la somme 
# --- Poids Radiaux ---
indices = np.arange(1, radial_lenght + 1)
x_i = np.cos(np.pi * indices / (radial_lenght+1))
r_i = r_m * (1 + x_i) / (1 - x_i)
w_x_cheby = (np.pi / (radial_lenght + 1)) * np.sin(np.pi * indices / (radial_lenght + 1))
jacobien_mapping = (2 * r_m) / (1 - x_i)**2
w_rad = w_x_cheby * jacobien_mapping * (r_i**2)

# --- Poids Angulaires (Lebedev) ---
directory_script = Path(__file__).parent
file_name = f"lebedev_{ordre_choisi}.txt"
lebedev_data = np.loadtxt(directory_script / file_name)
w_leb = lebedev_data[:, 2] * 4 * np.pi

w_angulaire_total = np.tile(w_leb, radial_lenght)
w_radial_total = np.repeat(w_rad, len(w_leb))
w_base = w_radial_total * w_angulaire_total # Poids combiné (radial * angulaire)
    
# --- Poids de Becke ---
w_becke = #les poids de Becke = une liste qui correspond aux poids de Becke 

#calcul des poids totaux
w_total = w_becke*w_base

#calcul de rho en les points considérés --> comment je vais les avoir ? 

#calcul de l'exponentielle 
    
    

#tests avec fonctions de référence 
