"""Graphes de tous les types de poids d'intégration, sur l'urée.

Lancer :  python diffusion_factors/graphe_poids.py              (ouvre la fenêtre)
     ou :  python diffusion_factors/graphe_poids.py poids.png    (enregistre l'image au lieu de l'afficher)

  1. Gauss-Tchebychev : poids w_i en fonction de x_i dans [-1, 1]
  2. Poids radiaux    : w(r) = w_i × dr/dx × r², pour chaque élément
  3. Lebedev          : directions sur la sphère, colorées par leur poids
  4. Becke            : w_A le long des liaisons C=O et C–N
  5. Becke            : carte dans le plan de la molécule (atome dont le poids domine)
  6. Poids totaux     : W = w_Becke × w_rad × w_ang de chaque point de grille, en fonction de sa distance au noyau
"""

import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

atomes_dir = Path(__file__).resolve().parent.parent
if str(atomes_dir) not in sys.path:
    sys.path.append(str(atomes_dir))

from becke_grid.becke_grid import generate_grid, gauss_chebyshev, radial_grid, lebedev
from parameters.grid import (
    BECKE_N_ITER, BRAGG_SLATER_RADII_ANGSTROM, LEBEDEV_ORDER, N_RADIAL, R_M,
)
from diffusion_factors.poids import becke_weights
from diffusion_factors.calcul import total_weights
from extract_parameters.extract_centers_atoms import extract_centers_atoms

COULEURS = {'H': 'tab:gray', 'C': 'black', 'N': 'tab:blue', 'O': 'tab:red'}

_, atom_dict = extract_centers_atoms(atomes_dir / "multiwfn_data" / "urea.txt")
nums = list(atom_dict)
centers = np.array([a['center'] for a in atom_dict.values()], dtype=float)
radii = np.array([BRAGG_SLATER_RADII_ANGSTROM[a['element']] for a in atom_dict.values()])
noms = [f"{a['element']}{n}" for n, a in atom_dict.items()]

fig = plt.figure(figsize=(17, 10))
fig.suptitle(f"Poids d'intégration — urée, points radiaux {N_RADIAL}, Lebedev {LEBEDEV_ORDER}")


# ---------------------------------------------------------------- 1. Gauss-Tchebychev
ax = fig.add_subplot(2, 3, 1)
for n, style in ((N_RADIAL['C'], 'o-'), (50, '.--')):
    x, w = gauss_chebyshev(n)
    ax.plot(x, w, style, ms=4, label=f"n = {n}  (Σ w = {w.sum():.4f})")
ax.set_title("1. Gauss-Tchebychev sur [-1, 1]")
ax.set_xlabel("x_i")
ax.set_ylabel("w_i")
ax.legend(fontsize=8, title="Σ w doit valoir ≈ 2", title_fontsize=8)


# ---------------------------------------------------------------- 2. Poids radiaux
ax = fig.add_subplot(2, 3, 2)
for el in R_M:
    r, w = radial_grid(N_RADIAL[el], R_M[el])
    ax.loglog(r, w, 'o-', ms=3, color=COULEURS[el], label=f"{el}  (r_m = {R_M[el]:.2f} bohr)")
ax.set_title("2. Poids radiaux (r² inclus)")
ax.set_xlabel("r (bohr)")
ax.set_ylabel("w_rad")
ax.legend(fontsize=8)


# ---------------------------------------------------------------- 3. Lebedev
ax = fig.add_subplot(2, 3, 3, projection='3d')
u, w_leb = lebedev(LEBEDEV_ORDER)
sc = ax.scatter(u[:, 0], u[:, 1], u[:, 2], c=w_leb, cmap='viridis', s=8)
fig.colorbar(sc, ax=ax, shrink=0.6, label="w × 4π")
ax.set_title(f"3. Lebedev : {len(w_leb)} directions\nΣ w = {w_leb.sum():.6f} (4π = {4 * np.pi:.6f})")
ax.set_box_aspect((1, 1, 1))


# ---------------------------------------------------------------- 4. Becke le long de liaisons
ax = fig.add_subplot(2, 3, 4)
liaisons = [(1, 2, '-'), (1, 3, '--')]          # C1=O2 et C1–N3 (numéros d'atomes)
for a, b, style in liaisons:
    A, B = nums.index(a), nums.index(b)
    t = np.linspace(-0.5, 1.5, 400)              # 0 = noyau a, 1 = noyau b
    ligne = centers[A] + t[:, None] * (centers[B] - centers[A])
    w = becke_weights(ligne, centers, radii, BECKE_N_ITER)
    for k in (A, B):
        ax.plot(t, w[k], style, color=COULEURS[atom_dict[nums[k]]['element']],
                label=f"w_{noms[k]}  sur {noms[A]}–{noms[B]}")
ax.axvline(0, color='k', lw=0.5)
ax.axvline(1, color='k', lw=0.5)
ax.set_title("4. Becke le long des liaisons\n(0 = 1er noyau, 1 = 2e noyau)")
ax.set_xlabel("position le long de la liaison")
ax.set_ylabel("poids de Becke")
ax.legend(fontsize=8)


# ---------------------------------------------------------------- 5. Carte de Becke dans le plan
ax = fig.add_subplot(2, 3, 5)
# Plan moyen de la molécule : les deux premières directions principales des noyaux
c0 = centers.mean(axis=0)
_, _, vt = np.linalg.svd(centers - c0)
e1, e2 = vt[0], vt[1]
s = np.linspace(-6, 6, 300)
S1, S2 = np.meshgrid(s, s)
plan = c0 + S1.ravel()[:, None] * e1 + S2.ravel()[:, None] * e2
w = becke_weights(plan, centers, radii, BECKE_N_ITER)
dominant = w.argmax(axis=0).reshape(S1.shape)
ax.imshow(dominant, origin='lower', extent=(s[0], s[-1], s[0], s[-1]), cmap='tab10',
          vmin=-0.5, vmax=9.5, alpha=0.35)
ax.contour(S1, S2, w.max(axis=0).reshape(S1.shape), levels=[0.5, 0.9], colors='k', linewidths=0.6)
proj = (centers - c0) @ np.array([e1, e2]).T
for k, (p1, p2) in enumerate(proj):
    ax.plot(p1, p2, 'o', color=COULEURS[atom_dict[nums[k]]['element']])
    ax.annotate(noms[k], (p1, p2), textcoords='offset points', xytext=(4, 4), fontsize=8)
ax.set_title("5. Becke dans le plan : atome dominant\n(contours : poids max = 0,5 et 0,9)")
ax.set_xlabel("bohr")
ax.set_ylabel("bohr")
ax.set_aspect('equal')


# ---------------------------------------------------------------- 6. Poids totaux
ax = fig.add_subplot(2, 3, 6)
cart_array, grid, quadrature_weights = generate_grid(atom_dict, R_M, N_RADIAL, LEBEDEV_ORDER)
W = total_weights(cart_array, quadrature_weights, centers, radii, BECKE_N_ITER)
n_pts = len(grid) // len(atom_dict)
deja = set()
for k, num in enumerate(nums):
    el = atom_dict[num]['element']
    sl = slice(k * n_pts, (k + 1) * n_pts)               # points générés par cet atome
    d = np.linalg.norm(grid[sl] - centers[k], axis=1)
    garde = W[sl] > 0
    ax.loglog(d[garde], W[sl][garde], '.', ms=1, alpha=0.3, color=COULEURS[el],
              label=el if el not in deja else None)
    deja.add(el)
ax.set_title(f"6. Poids totaux W des {len(grid)} points\n(W < 1e-12 hors du graphe)")
ax.set_ylim(1e-12, None)
ax.set_xlabel("distance au noyau de son atome (bohr)")
ax.set_ylabel("W")
ax.legend(markerscale=10, fontsize=8)


fig.tight_layout()
if len(sys.argv) > 1:
    fig.savefig(sys.argv[1], dpi=120)
    print(f"Image enregistrée : {sys.argv[1]}")
else:
    plt.show()
