"""Paramètres de la grille d'intégration (Becke 1988, sec. IV et Annexe).

Les densités Multiwfn sont calculées sur cette grille :
la changer impose de les regénérer.
"""

from parameters.constants import ANGSTROM_TO_BOHR

BRAGG_SLATER_RADII_ANGSTROM = {'H': 0.35, 'C': 0.70, 'N': 0.65, 'O': 0.60}

LEBEDEV_ORDER = 53

BECKE_N_ITER = 3

N_RADIAL = {'H': 60, 'C': 60, 'N': 60, 'O': 60}

R_M = {
    element: 0.5 * radius * ANGSTROM_TO_BOHR
    for element, radius in BRAGG_SLATER_RADII_ANGSTROM.items()
}
