# -*- coding: utf-8 -*-
"""
Calcul et affichage 3D de la densité résiduelle Delta_rho
"""
import os
import sys
import numpy as np
import matplotlib.pyplot as plt

if sys.stdout.encoding and sys.stdout.encoding.lower() != 'utf-8':
    try:
        sys.stdout.reconfigure(encoding='utf-8')
    except Exception:
        pass

# === IMPORTS ===
from FS_expérimentaux_dict import *
from FS_théorique_dynamique_dict import *
from FS_théorique_statique_dict import *

# ==============================================================
# PARAMÈTRES DE MAILLE
# ==============================================================
a = 5.578   # Å
b = 5.578
c = 4.686

# Angle de la maille
alpha = 90 * np.pi / 180
beta  = 90 * np.pi / 180
gamma = 90 * np.pi / 180

# Volume réduit
v = np.sqrt(
    1
    - np.cos(alpha)**2
    - np.cos(beta)**2
    - np.cos(gamma)**2
    + 2 * np.cos(alpha) * np.cos(beta) * np.cos(gamma))

# Volume de la maille
V= a * b * c * v

# Vecteurs directs (base cartésienne)
a1 = np.array([a, 0, 0])
a2 = np.array([b * np.cos(gamma), b * np.sin(gamma), 0])
a3 = np.array([
    c * np.cos(beta),
    c * (np.cos(alpha) - np.cos(beta) * np.cos(gamma)) / np.sin(gamma),
    c * v / np.sin(gamma)
])

# Vecteurs réciproques (base cartésienne)
b1 = np.array([
    1 / a,
    -np.cos(gamma) / (a * np.sin(gamma)),
    (np.cos(gamma) * np.cos(alpha) - np.cos(beta)) / (a * v * np.sin(gamma))
])

b2 = np.array([
    0,
    1 / (b * np.sin(gamma)),
    (np.cos(gamma) * np.cos(beta) - np.cos(alpha)) / (b * v * np.sin(gamma))
])

b3 = np.array([
    0,
    0,
    np.sin(gamma) / (c * v)
])


# ==============================================================
# RÉFLEXIONS COMMUNES ET FACTEURS DE STRUCTURE
# ==============================================================
# vérification que les clés sont communes aux trois dicts
common_keys = (set(FS_théorique_dynamique)
               & set(FS_théorique_statique)
               # & set(FS_expérimentaux)
               ) - {(0, 0, 0)} # On exclue la réflection directe

missing = set(FS_théorique_dynamique) - common_keys
if missing:
    print(f"⚠ {len(missing)} réflexions absentes d'un dictionnaire, ignorées.")

F_hkl_list = []
Gx_arr     = []
Gy_arr     = []
Gz_arr     = []

for e in common_keys:
    h_r, k_r, l_r = e
    amp_stat  = np.sqrt(FS_théorique_statique[e][0]**2  + FS_théorique_statique[e][1]**2)
    amp_dyn   = np.sqrt(FS_théorique_dynamique[e][0]**2 + FS_théorique_dynamique[e][1]**2)
    phi       = FS_théorique_dynamique[e][2]

    # Facteur 2 pour les réflexions sans conjuguée de Friedel (-h, -k, -l) dans le jeu (ex. l > 0)
    poids_friedel = 2.0 if (-h_r, -k_r, -l_r) not in common_keys else 1.0
    F_hkl_list.append(poids_friedel * (amp_stat - amp_dyn) * np.exp(1j * phi))
    Gx_arr.append(h_r * b1[0])
    Gy_arr.append(h_r * b1[1] + k_r * b2[1])
    Gz_arr.append(h_r * b1[2] + k_r * b2[2] + l_r * b3[2])

F_hkl  = np.array(F_hkl_list)
Gx_arr = np.array(Gx_arr)
Gy_arr = np.array(Gy_arr)
Gz_arr = np.array(Gz_arr)

# ==============================================================
# INDICES ET PAS (1 MAILLE PÉRIODIQUE, FIN ET AU CRITÈRE DE SHANNON)
# ==============================================================
hmax = max(abs(h) for h, _, _ in common_keys)
kmax = max(abs(k) for _, k, _ in common_keys)
lmax = max(abs(l) for _, _, l in common_keys)


def nb_points_periodique(longueur, indice_max, pas_cible=0.10):
    """Retourne un nombre pair de points tel que pas = longueur / N
    soit <= pas_cible et strictement inférieur à la limite de Shannon."""
    pas_max = pas_cible
    if indice_max > 0:
        pas_shannon = longueur / (2 * indice_max)
        pas_max = min(pas_cible, 0.99 * pas_shannon)
    n = max(2, int(np.ceil(longueur / pas_max)))
    if n % 2 != 0:
        n += 1  # N pair pour échantillonner exactement 0 et L/2 (plans de symétrie)
    return n


# Une seule maille [0, a) x [0, b) x [0, c) suffit par périodicité de la série de Fourier.
# Le pas divise exactement a, b, c pour éviter toute dérive d'échantillonnage.
dmin1, dmax1 = 0.0, a
dmin2, dmax2 = 0.0, b
dmin3, dmax3 = 0.0, c

pas_cible = 0.10  # Å — plus fin que la limite de Shannon (~0.174 Å)
Nx = nb_points_periodique(a, hmax, pas_cible)
Ny = nb_points_periodique(b, kmax, pas_cible)
Nz = nb_points_periodique(c, lmax, pas_cible)

pas_x = (dmax1 - dmin1) / Nx
pas_y = (dmax2 - dmin2) / Ny
pas_z = (dmax3 - dmin3) / Nz

x_vals = np.linspace(dmin1, dmax1, Nx, endpoint=False)
y_vals = np.linspace(dmin2, dmax2, Ny, endpoint=False)
z_vals = np.linspace(dmin3, dmax3, Nz, endpoint=False)

X, Y, Z = np.meshgrid(x_vals, y_vals, z_vals, indexing='ij')  # (Nx, Ny, Nz)

print(f"Grille 1 maille périodique : {Nx}×{Ny}×{Nz} = {X.size} points "
      f"(pas : dx={pas_x:.4f} Å, dy={pas_y:.4f} Å, dz={pas_z:.4f} Å)")

# Calcul vectorisé par séparabilité des exponentielles 1D :
# exp(+2i*pi*(x*Gx + y*Gy + z*Gz)) = exp(+2i*pi*x*Gx) * exp(+2i*pi*y*Gy) * exp(+2i*pi*z*Gz)
Ex = np.exp(2j * np.pi * np.outer(x_vals, Gx_arr))  # (Nx, M)
Ey = np.exp(2j * np.pi * np.outer(y_vals, Gy_arr))  # (Ny, M)
Ez = np.exp(2j * np.pi * np.outer(z_vals, Gz_arr))  # (Nz, M)

Delta_rho_grid = np.empty((Nx, Ny, Nz), dtype=complex)
for iz in range(Nz):
    Delta_rho_grid[:, :, iz] = Ex @ (Ey * (F_hkl * Ez[iz])).T

print(f'Calcul terminé — {Delta_rho_grid.size} points ({len(F_hkl)} réflexions).')


values = np.real(Delta_rho_grid) / V   # (Nx, Ny, Nz)

x_flat = X.ravel()
y_flat = Y.ravel()
z_flat = Z.ravel()
v_flat = values.ravel()

# ==============================================================
# RECHERCHE ET AFFICHAGE DU MAXIMUM
# ==============================================================
# 1. On trouve l'indice "flat" (linéaire) du maximum
idx_flat_max = np.argmax(values)

# 2. On convertit cet indice linéaire en indices 3D (i, j, k)
idx_3d_max = np.unravel_index(idx_flat_max, values.shape)

# 3. On récupère la valeur et les coordonnées physiques correspondantes
max_val = values[idx_3d_max]
x_max = X[idx_3d_max]
y_max = Y[idx_3d_max]
z_max = Z[idx_3d_max]

print("\n" + "="*40)
print("ANALYSE DU MAXIMUM DE DENSITÉ")
print("="*40)
print(f"Valeur maximale de Delta_rho : {max_val:.6f} e/Å³")
print(f"Indices dans la grille (i, j, k) : {idx_3d_max}")
print(f"Coordonnées cartésiennes (Å)   : x = {x_max:.3f}, y = {y_max:.3f}, z = {z_max:.3f}")
print("="*40)

# ==============================================================
# SAUVEGARDE DE x_flat, y_flat, z_flat, v_flat
# ==============================================================
save_path = os.path.join(os.path.dirname(__file__), 'delta_rho_flat.npz') if '__file__' in globals() else 'delta_rho_flat.npz'
np.savez(save_path,
         x_flat=x_flat,
         y_flat=y_flat,
         z_flat=z_flat,
         v_flat=v_flat)
print(f"Données plates sauvegardées dans {save_path}")


