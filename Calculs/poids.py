import numpy as np 
import matplotlib.pyplot as plt 
from pathlib import Path
from pyscf.data import radii
from pyscf.data.elements import charge as elements_proton
from pyscf.data.elements import _std_symbol_without_ghost
from pyscf import __config__
from pyscf.data.elements import charge

ordre_choisi = 53 
radial_lenght = 50
BRAGG_RADII = radii.BRAGG #elles sont en BOHR
rm = {charges : 0.5*BRAGG_RADII[charges] for charges in range(119)}


#Poids angulaires (Lebedev) (on retourne un array de )
directory_script = Path(__file__).parent
file_name = f"lebedev_{ordre_choisi}.txt"
lebedev_data = np.loadtxt(directory_script / file_name)
w_leb = lebedev_data[:, 2] * 4 * np.pi #on a bien un array dont la taille dépend de l'ordre choisi

print(w_leb[:10])
print(sum(w_leb[::])/(4*np.pi))
print(len(w_leb))

#Poids radiaux 
indices = np.arange(1, radial_lenght + 1)
x_i = np.cos(np.pi * indices / (radial_lenght + 1))
w_x_cheby = (np.pi / (radial_lenght + 1)) * np.sin(np.pi * indices / (radial_lenght + 1))

r_i = {}
w_rad = {}
for el in rm.keys():
    r_i[el] = rm[el] * (1 + x_i) / (1 - x_i)
    jacobien = (2 * rm[el]) / (1 - x_i)**2
    w_rad[el] = w_x_cheby * jacobien * r_i[el]**2

#Poids de Becke pour chaque atome 
#les r_i sont définis précédemment 

def p(nu):
    return 1.5 * nu - 0.5 * nu**3
#points = 
def becke_weights(points, centers, Z, k=3, adjust=True):
    """Retourne w de forme (M, N) : w[A, n] = poids de l'atome A au point n."""
    M = len(centers)

    # d[A, n] : distance du point n à l'atome A
    d = np.linalg.norm(points[None, :, :] - centers[:, None, :], axis=2)

    # R[A, B] : distance entre atomes
    R = np.linalg.norm(centers[:, None, :] - centers[None, :, :], axis=2)
    np.fill_diagonal(R, 1.0)                       # évite la division par 0

    # mu[A, B, n] = (d_A - d_B) / R_AB
    mu = (d[:, None, :] - d[None, :, :]) / R[:, :, None]

    if adjust:                                     # ajustement de taille de Becke
        rad = np.array([BRAGG_RADII[z] for z in Z])
        chi = rad[:, None] / rad[None, :]
        u = (chi - 1) / (chi + 1)
        a = np.clip(u / (u**2 - 1), -0.5, 0.5)
        nu = mu + a[:, :, None] * (1 - mu**2)
    else:
        nu = mu

    for _ in range(k):                             # f_k = p(p(p(nu)))
        nu = p(nu)

    s = 0.5 * (1 - nu)
    idx = np.arange(M)
    s[idx, idx, :] = 1.0                           # on exclut j = i du produit

    P = s.prod(axis=1)                             # (M, N) : produit sur j
    return P / P.sum(axis=0)                       # normalisation : somme sur A = 1

#définir les poids 