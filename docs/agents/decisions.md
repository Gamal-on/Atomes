# Paramètres à choisir et décisions prises

## Décisions déjà prises (2026-12-13)

| décision | raison |
|---|---|
| Regénérer les densités Multiwfn **plus tard**, rendre le code juste d'abord | le décalage grille/densités est connu et documenté |
| `generate_grid` est considérée comme juste, à part le nombre de points radiaux qui devrait dépendre de l'élément (désormais possible) | relecture le 2026-12-13 |
| Tous les choix vont dans `parameters/`, les modules reçoivent tout en arguments | un dossier = une tâche, pas de dépendance cachée |
| Une seule table de rayons (Bragg-Slater, H = 0,35 Å comme chez Becke) pour r_m et pour les poids de Becke | éviter deux sources qui divergent |
| Retrait de pyscf | servait seulement à lire une table de rayons, et n'était installé nulle part |
| Bohr = 0,529177210903 Å (CODATA 2018), Å → bohr défini comme l'inverse | trois valeurs incohérentes coexistaient |
| Points de grille, poids de quadrature et formules (Tchebychev, transformation radiale, Lebedev) écrits à un seul endroit (`becke_grid`) | `total_weights` les recalculait et pouvait diverger en silence |
| `diffusion_factors/calcul.py` ne contient que des fonctions | séparation bibliothèque / script |

## Décisions prises le 2026-12-14 (branche `test_intégration`)

| décision | raison |
|---|---|
| `N_RADIAL = 60` pour H, C, N, O (`467 520` points avec Lebedev 53) | $q_{\max} = 9.59\text{ bohr}^{-1}$ dans `FS expérimentaux.hkl` ($\sin\theta/\lambda = 1.44\text{ \AA}^{-1}$) ; assure $\le 10^{-5}$ e⁻ sur C/N/O et $< 10^{-3}$ e⁻ sur H |
| Regénération des densités Multiwfn sur `N_RADIAL = 60` + ajout de `urea_molecular_density.txt` | aligne les données sur la grille (`5.00e-08` bohr) et fournit $\rho_{\text{mol}}$ pour Hirshfeld |
| Vérification automatique des coordonnées `(x, y, z)` via `extract_parameters/verify_grid.py` appelée dans `main.py` après `generate_grid` | garde l'ordre actuel de `main.py` tout en empêchant tout décalage silencieux grille/densités |

## Décisions prises le 2026-12-14 avec Garance (PR #29)

| décision | raison |
|---|---|
| Partie 4 de `main.py` = facteurs de diffusion en entier (poids, intégrales, grille de q, f_j) ; partie 5 = Debye-Waller et facteurs de structure | découpage voulu par Garance |
| Grille de q rangée dans le state (`QGrid`), f_j rangés dans `atom_dict[n]['form_factor']`, alignés sur `q_grid.norms` | même logique que la grille réelle et `rho` |
| `Q_MAX = 10` bohr⁻¹, `N_Q = 201` (`parameters/q_grid.py`) | couvre les réflexions du .hkl (q max 9,59 bohr⁻¹) |
| `form_factor_spherical` = moyenne exacte sinc | même résultat que la moyenne de Lebedev, en plus exact et 1000 fois plus rapide |
| Intégration **multicentre** conservée : chaque ρ_j est connue sur les sous-grilles de tous les atomes, avec W = w_quad × w_Becke | méthode de Becke ; une intégration monocentre (sous-grille de j seule, poids de quadrature seuls) donne la même précision sur des densités de Slater, mais elle est moins sûre près des noyaux voisins |

## Paramètres encore à choisir

Les groupes 1 et 2 sont à décider **avant** de regénérer les densités : elles sont calculées sur la grille.

### 1. Données d'entrée (Multiwfn)

| paramètre | aujourd'hui | question |
|---|---|---|
| Géométrie de l'urée | `urea.txt` (molécule plane, 8 atomes) | géométrie optimisée ou géométrie du cristal ? |
| Méthode et base du calcul | celles du fichier .wfn d'origine, non documentées dans le dépôt | lesquelles ? les mêmes pour la molécule et les atomes isolés ? |
| Densité moléculaire ρ_mol | `multiwfn_data/urea_molecular_density.txt` (molécule isolée `urea.txt`, RHF) | suffisante ou faut-il une densité dans le cristal (CRYSTAL14 / environnement cristallin) ? |
| Atomes isolés (promolécule) | `examples/atomwfn` (`ROHF,UB3LYP_6-31Gx_6d`) ; O légèrement anisotrope (`0.029` e⁻) | garder `atomwfn` ou passer à des profils strictement sphériques (`examples/atmrad`) ? |

### 2. Grille d'intégration (`parameters/grid.py`)

| paramètre | aujourd'hui | Becke 1988 | remarque |
|---|---|---|---|
| `N_RADIAL` par élément | **60** pour tous | H 20 ; C, N, O 25 ; +10 pour l'atome central | calibré pour $q_{\max} = 9.59\text{ bohr}^{-1}$ (validation.md) |
| `R_M` par élément | ½ × rayon pour tous | ½ × rayon **sauf H** (rayon entier) | voir ci-dessous |
| `LEBEDEV_ORDER` | 53 (974 directions) pour tous | 50 à 194 directions, environ 2 fois plus pour l'atome central | un ordre par élément n'est pas encore possible |
| Coupure à grande distance | aucune (points jusqu'à environ 107 bohr) | aucune | l'ancienne grille coupait à 50 bohr |

**r_m de l'hydrogène** : le code donne r_m(H) = 0,331 bohr, Becke 0,661 bohr. Pour suivre Becke, ajouter dans `parameters/grid.py` :

```python
R_M['H'] = BRAGG_SLATER_RADII_ANGSTROM['H'] * ANGSTROM_TO_BOHR
```

Garance n'a pas encore tranché. Effet mesuré sur la précision : faible ; c'est surtout une question de fidélité au papier.

### 3. Partition de Becke

| paramètre | aujourd'hui | Becke |
|---|---|---|
| Table de rayons | `BRAGG_SLATER_RADII_ANGSTROM` | la même |
| Ajustement de taille (Annexe) | oui (on passe les rayons) | oui |
| `BECKE_N_ITER` (k) | 3 | 3 |

### 4. Facteurs de diffusion

| paramètre | aujourd'hui | question |
|---|---|---|
| Densité de l'atome j | w_j^H × ρ_promolécule (= atome isolé) | passer à w_j^H × ρ_mol : le fichier existe, il reste à le charger |
| Vecteurs q | normes seulement : `q_grid.norms`, 0 à 10 bohr⁻¹ | réflexions (h, k, l) du .hkl, converties en q, dans `q_grid.vectors` |
| f_j sphérique ou vectoriel | sphérique (`form_factor_spherical`), réel | vectoriel (`form_factor`, complexe) pour garder l'asphéricité de Hirshfeld dans le facteur de structure ? |
| Convention | e^{+i q·(r − R_j)}, 2π inclus, q en bohr⁻¹ | à confirmer et garder jusqu'au facteur de structure |
| q maximal (sin θ/λ maximal) | $q_{\max} = 9.59\text{ bohr}^{-1}$ ($\sin\theta/\lambda = 1.442\text{ \AA}^{-1}$) dans `FS expérimentaux.hkl` (1 045 réflexions, médiane $7.32\text{ bohr}^{-1}$) | a fixé `N_RADIAL = 60` |

### 5. Cristal et facteur de structure

| paramètre | aujourd'hui | question |
|---|---|---|
| Maille | 5,578 / 4,686 Å (scripts) ou 5,661 / 4,712 Å (CIF) | laquelle, à quelle température ? |
| Groupe d'espace, positions | P -4 2₁ m, 2 molécules par maille | positions fractionnaires (source ?) |
| Agitation thermique | U_ij de Birkedal à 123 K, H approximés | table définitive, traitement de H |
| Comparaison à l'expérience | — | facteur d'échelle, extinction, référence statique ou dynamique (CRYSTAL14) |

### 6. Unités

Unités atomiques en interne : à garder. Toute conversion passe par `parameters/constants.py`.
