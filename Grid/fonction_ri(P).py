import numpy as np
<<<<<<< HEAD
import matplotlib.pyplot as plt 
from mpl_toolkits.mplot3d import Axes3D
from pathlib import Path

#rayon de Bragg-Slater
rm = 

#le but est de plot notre fonction r_i
ANGSTROM_TO_BOHR = 1.8897259886
def r_i(P):
    i=np.arange(1,P+1)
    x_i=np.cos(i*np.pi/(P+1))
    r_i=rm*(1+x_i)/(1-x_i)
    return r_i

def plot_ri(P):
    r_is=r_i(P)
    i=np.arange(1,P+1)
    grid_bohr = r_is * ANGSTROM_TO_BOHR
    plt.figure(figsize=(8, 5))
    plt.plot(r_is, i, marker='o', markersize=4, linestyle='-', color='#1f77b4')
    plt.xlabel('Rayon r_i')
    plt.ylabel('indice i')
    plt.title(f"Distribution des poitns radiaux")
    plt.xscale('log')
    
    
=======
import matplotlib.pyplot as plt
from scipy.linalg import eigh_tridiagonal

# --- 1. Paramètres exacts de l'interface graphique (Figure 1.4, en u.a. : hbar = 1) ---
mu = 4668.0        # masse réduite effective (u.a.)
alpha = 1.3696     # largeur de la barrière gaussienne (u.a.)
c = 0.05684        # hauteur de la barrière gaussienne (u.a.)
omega = 0.004      # pulsation harmonique (u.a.)
De = 0.04764       # décalage vertical pour ramener le fond des puits à V = 0 (u.a.)
j = 0              # nombre quantique orbital

# --- 2. Grille spatiale ---
x0, xL = -5.0, 5.0
Nx = 1000          # grille fine (Nx=200 dans l'interface, 1000 donne des courbes très lisses)
x = np.linspace(x0, xL, Nx)
dx = x[1] - x[0]

# Définition du potentiel analytique V(x)
V = 0.5 * mu * (omega**2) * (x**2) + c * np.exp(-alpha * (x**2)) - De
if j > 0:
    V += (j * (j + 1)) / (2 * mu * (x**2 + 1e-12))

# --- 3. Résolution de Schrödinger 1D par différences finies ---
n_states = 8       # 8 premiers états propres comme sur la Figure 1.4
diag = (1.0 / (mu * dx**2)) + V[1:-1]
off_diag = -0.5 / (mu * dx**2) * np.ones(Nx - 3)

energies, wavefunctions = eigh_tridiagonal(
    diag, off_diag, select='i', select_range=(0, n_states - 1)
)

# Reconstruction et normalisation des densités de probabilité |psi_n(x)|^2
prob_densities = np.zeros((Nx, n_states))
for n in range(n_states):
    psi = np.zeros(Nx)
    psi[1:-1] = wavefunctions[:, n]
    norm = np.sqrt(np.trapezoid(psi**2, x))
    psi /= norm
    prob_densities[:, n] = psi**2

# Affichage des énergies calculées (vérification avec l'énoncé)
for n in range(3):
    print(f"E_{n+1} = {energies[n]:.6f} u.a. ({energies[n]*1e3:.3f} x 10^-3 u.a.)")

# --- 4. Tracé fidèle au style de la Figure 1.4 ---
fig, ax = plt.subplots(figsize=(8.5, 5.2), dpi=120)

# Potentiel en magenta/violet clair
ax.plot(x, V, color='#d65db1', lw=1.6, label='Potential energy')

# Facteur d'échelle visuel pour les densités de probabilité |psi_n|^2
scale = 0.0014

for n in range(n_states):
    E_n = energies[n]
    # Ligne de niveau d'énergie en pointillés
    ax.axhline(
        E_n, xmin=0.05, xmax=0.95, color='#5c85d6', linestyle='-.', lw=0.8,
        label='Energy' if n == 0 else ""
    )
    # Densité de probabilité |psi_n|^2 décalée à la hauteur E_n
    ax.plot(
        x, E_n + scale * prob_densities[:, n],
        color='#5e17eb', lw=1.3, label=f'$|\\psi_{{{n+1}}}|^2$'
    )

# Mise en forme de la figure
ax.set_title("Potential energy profile", fontsize=12, pad=14, color='#333333')
ax.set_xlabel("$x$-coordinate (a.u.)", fontsize=11, labelpad=8, color='#333333')
ax.set_ylabel("Energy (a.u.)", fontsize=11, labelpad=8, color='#333333')

ax.set_xlim(-5.2, 5.2)
ax.set_ylim(-0.001, 0.027)
ax.set_yticks([0, 0.005, 0.01, 0.015, 0.02, 0.025])
ax.set_yticklabels(['0', '0.005', '0.01', '0.015', '0.02', '0.025'])

# Grille discrète et suppression des bordures du cadre comme sur la capture
ax.grid(True, linestyle='-', alpha=0.25, color='#cccccc')
for spine in ax.spines.values():
    spine.set_visible(False)
ax.tick_params(length=0, labelsize=9.5, colors='#333333')

# Légende placée à droite en dehors du graphique
ax.legend(
    loc='center left', bbox_to_anchor=(1.02, 0.45),
    frameon=False, fontsize=9.5, labelspacing=0.35
)

plt.tight_layout()
plt.show()
>>>>>>> integration
