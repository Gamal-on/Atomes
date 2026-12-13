# Becke 1988 : résumé détaillé

A. D. Becke, « A multicenter numerical integration scheme for polyatomic molecules », *J. Chem. Phys.* **88**, 2547 (1988), doi 10.1063/1.454033. Garance dispose d'une traduction française (8 pages). C'est le papier sur lequel reposent `becke_grid/` et `diffusion_factors/poids.py`.

## Idée (sec. II)

On veut I = ∫ F(r) d³r pour une molécule. On attribue à chaque noyau n un poids w_n(r) tel que :

- Σ_n w_n(r) = 1 en tout point (éq. 3) ;
- w_n vaut 1 près de son noyau et s'annule continûment près des autres.

Alors F = Σ_n w_n F (éq. 4-5) et I = Σ_n I_n avec I_n = ∫ w_n F d³r (éq. 6-7). Chaque I_n est une intégrale « atomique », évaluée en coordonnées sphériques centrées sur n. Ce sont des « cellules floues » qui se chevauchent.

La même décomposition s'applique à l'équation de Poisson ∇²V = −4πρ (éq. 8), qui devient un ensemble de problèmes monocentriques.

## Poids nucléaires (sec. III)

1. Coordonnée elliptique : μ_ij = (r_i − r_j) / R_ij (éq. 11), entre −1 et 1 ; μ_ij = 0 est le plan médiateur de i et j.
2. Fonction échelon s(μ) = 1 si μ ≤ 0, 0 sinon (éq. 12) ; le produit P_i = Π_{j≠i} s(μ_ij) (éq. 13) est la cellule de Voronoï de i.
3. Lissage : polynôme p(μ) = 3μ/2 − μ³/2 (éq. 19), itéré k fois : f_k = p∘p∘…∘p (éq. 20) ; s_k(μ) = ½ (1 − f_k(μ)) (éq. 21). Contraintes : s(−1) = 1, s(1) = 0, s'(±1) = 0 (éq. 14-15). Plus k est grand, plus s est raide ; k infini redonne l'échelon.
4. **k = 3** pour tout le papier : si k est trop petit, le point de rebroussement du noyau voisin n'est pas assez éteint ; trop grand, on retrouve des cellules discrètes.
5. Normalisation : w_n = P_n / Σ_m P_m, la somme incluant m = n (éq. 22).

P_i vaut 1 au noyau i et 0 sur tout autre noyau j, ainsi que sur la demi-droite qui part de j vers l'infini le long de l'axe ij.

## Annexe : ajustement de la taille des atomes

Dans une molécule hétéronucléaire, couper au milieu des liaisons n'est pas « juste ». On déplace les frontières (surfaces où s = ½) :

- ν_ij = μ_ij + a_ij (1 − μ_ij²) (A2), avec |a_ij| ≤ ½ (A3) pour garder la monotonie ; on utilise s(ν_ij) au lieu de s(μ_ij) (A1).
- On impose qu'au point où l'axe ij coupe la frontière, r_i / r_j = R_i / R_j ≡ χ, rapport des rayons de Bragg-Slater (A4).
- u_ij = (χ − 1)/(χ + 1) (A6), a_ij = u_ij / (u_ij² − 1) (A5). Si |a_ij| > ½, on le borne à ±½ (cela arrive quand les rayons diffèrent d'un facteur supérieur à environ 2,4).
- a_ji = −a_ij, donc s(ν_ij) + s(ν_ji) = 1.
- Rayons de Bragg-Slater : Slater, J. Chem. Phys. 41, 3199 (1964). Pour H, Becke prend **0,35 Å** au lieu des 0,25 Å de Slater.
- Toutes les intégrales polyatomiques du papier utilisent cet ajustement : il donne des résultats nettement meilleurs.

## Intégration monocentrique (sec. IV)

I_n = ∫∫ F_n(r, Ω) r² dr dΩ (éq. 24).

**Partie angulaire** : quadratures de Lebedev, qui intègrent exactement les harmoniques sphériques jusqu'à un ordre l. Becke utilise les ordres 11, 17 et 23 (50, 110 et 194 points), de symétrie octaédrique. Environ 100 à 200 points angulaires suffisent pour 5 à 6 chiffres significatifs ; il en faut un nombre modéré parce que les fonctions de coupure sont raides entre les noyaux.

**Partie radiale** : Gauss-Tchebychev de 2e espèce (Abramowitz-Stegun), choisie parce que points et poids ont des formules analytiques. Changement de variable de [-1, 1] vers [0, ∞[ :

r = r_m (1 + x) / (1 − x)    (éq. 25)

r_m est le point milieu (x = 0). **r_m = ½ × rayon de Bragg-Slater, sauf pour l'hydrogène** (pas de facteur ½).

**Nombre de points radiaux** (règle empirique, précision relative d'environ 1e-5) : 20 pour H, puis 5 de plus par couche électronique : 25 de Li à Ne, 30 de Na à Ar.

## Tests (sec. V)

Densité modèle : somme de densités atomiques Hartree-Fock libres (Clementi-Roetti), c'est-à-dire une **promolécule**, comme nos données Multiwfn. Intégrandes : ρ, ρ^{4/3} (échange), ρ^{5/3} (énergie cinétique), V_el ρ, V_nucl ρ.

Diatomiques (exact / 50 points angulaires / 110 points) :

| | ρ | ρ^{4/3} | ρ^{5/3} | V_el ρ | \|V_nucl ρ\| |
|---|---|---|---|---|---|
| H₂ exact | 2,00000 | 0,660758 | 0,257193 | 2,25704 | 3,22008 |
| H₂ 50 / 110 | 1,99998 / 2,00000 | 0,660746 / 0,660751 | 0,257190 / 0,257190 | 2,25700 / 2,25702 | 3,22005 / 3,22007 |
| N₂ exact | 14,0001 | 15,9961 | 34,3728 | 148,988 | 303,106 |
| N₂ 50 / 110 | 14,0003 / 14,0000 | 15,9963 / 15,9961 | 34,3733 / 34,3729 | 148,990 / 148,988 | 303,115 / 303,109 |
| P₂ exact | 30,0001 | 56,3134 | 220,002 | 737,814 | 1749,64 |
| P₂ 50 / 110 | 29,9993 / 30,0001 | 56,3143 / 56,3135 | 220,004 / 220,001 | 737,818 / 737,814 | 1749,74 / 1749,73 |

Polyatomiques, charge totale (exact / grille grossière / grille fine) ; grossière : 50 points angulaires (110 pour l'atome central), fine : 110 (194 pour l'atome central), avec 10 points radiaux de plus pour l'atome central (sauf C dans CO₂, linéaire) :

| molécule | exact | grossière | fine |
|---|---|---|---|
| CO₂ | 22,0001 | 22,0004 | 21,9995 |
| H₂O | 10,0000 | 10,0006 | 10,0001 |
| BF₃ | 31,9999 | 32,0003 | 32,0003 |
| NH₃ | 10,0000 | 10,0013 | 10,0001 |
| CH₄ | 10,0000 | 10,0020 | 10,0002 |
| PF₅ | 59,9998 | 60,0029 | 59,9986 |
| SF₆ | 69,9997 | 70,0051 | 69,9995 |

Précision relative : environ 1e-4 avec la grille grossière, 1e-5 avec la fine.

## Conclusions

- 5 à 6 chiffres significatifs avec quelques milliers de points par atome.
- Une précision absolue extrême est rarement utile : les grandeurs chimiques sont des différences (molécule moins atomes), et les erreurs se compensent si les calculs sont cohérents.
- On peut réduire fortement le nombre de points dans les molécules symétriques grâce à la symétrie des grilles de Lebedev.
