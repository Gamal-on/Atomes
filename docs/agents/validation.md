# Vérifications numériques

Toutes ces vérifications ont été faites le 2026-12-13, sur l'urée avec les paramètres de `parameters/grid.py` (19 points radiaux, Lebedev 53), sauf mention contraire. Elles servent de référence : si une modification change ces chiffres, c'est qu'elle change les résultats.

## Comment les relancer

| commande (depuis la racine) | vérifie |
|---|---|
| `python diffusion_factors/test_poids.py` | Tchebychev, poids radiaux, Lebedev, partition de Becke (somme 1, valeur 1 sur son noyau), intégrales de gaussiennes : 7 tests |
| `python diffusion_factors/test_calcul.py` | `form_factor` sur cas analytiques et vraies densités Multiwfn de l'urée jusqu'à $q = 9.6\text{ bohr}^{-1}$ : 7 tests |
| `python -m docs.agents.scripts.check_integration` | charge d'une promolécule analytique et f(q) de l'hydrogène 1s, pour 19, 25, 40 et 80 points radiaux |
| `python -m docs.agents.scripts.check_multiwfn_grid` | les fichiers de `multiwfn_data/` ont-ils été calculés sur la grille actuelle ? |

## Quadratures (`test_poids.py`)

- Tchebychev, n = 19 : Σw = 1,995886 (2e-3 de 2, normal), ∫ x dx = 0 et ∫ √(1−x²) dx = π/2 exacts à 1e-12.
- Radial : ∫ e^{−r} r² dr à 1e-4 près (C) et 3e-3 près (H) avec 19 points ; 2e-9 avec 50 points.
- Lebedev 53 : Σw = 4π et moments ∫ x², ∫ x⁴, ∫ x²y² exacts à 1e-10.
- Becke : Σ_A w_A = 1 à 1e-12 près, 0 ≤ w ≤ 1, w_A = 1 sur le noyau A, pour H₂O et l'urée.
- Gaussiennes normalisées sur chaque atome : intégrales égales à 1 à 2e-3 près.

## Poids de Becke

- Diatomique C–H (2 bohr) : sur l'axe, w_C = ½ là où r_C/r_H = 2,00000, exactement R_C/R_H = 0,70/0,35. Le décalage de l'Annexe est donc correct.
- Comparaison avec une implémentation naïve point par point des éq. 11-22 et A1-A6 : écart maximal 3e-16 sur 2000 points autour de l'urée.
- Dans l'urée, |a_ij| ≤ 0,375 : la borne ±½ ne s'applique jamais.
- Exemple de frontière : liaison N3–H4 (1,90 bohr), frontière à 0,95 bohr de N sans ajustement, à 1,23 bohr avec.

## Ordre des points

La grille reconstruite à partir de `radial_grid` et `lebedev` coïncide avec celle de `generate_grid` à 5e-14 près : le poids `np.outer(w_rad, w_ang).ravel()` correspond bien au point k = couche × n_ang + direction.

## Convergence de l'intégration (`check_integration`)

Densité à pointe sur chaque noyau (Σ_A Z_A (Z_A³/8π) e^{−Z_A r}, 32 électrons au total) :

| points radiaux | ∫ρ | écart relatif |
|---|---|---|
| 19 | 32,00216 | 6,7e-5 |
| 25 | 31,99980 | 6,3e-6 |
| 40 | 31,99996 | 1,1e-6 |
| 80 | 31,9999998 | 7e-9 |

Avec 25 points (règle de Becke pour C, N, O), on retrouve la précision de Becke (environ 1e-5).

## Facteur de diffusion (`check_integration`)

Densité 1s de l'hydrogène, e^{−2r}/π, centrée sur H4 et intégrée sur toute la grille multicentrique. Valeur exacte : f(q) = 16/(4 + q²)². q en bohr⁻¹, direction (0,6 ; 0,8 ; 0) :

| | q = 0 | 1 | 2 | 4 | 8 | \|Im f\| max |
|---|---|---|---|---|---|---|
| exact | 1 | 0,64 | 0,25 | 0,04 | 0,00346 | 0 |
| 19 points | 0,99987 | 0,63954 | 0,2519 | 0,04451 | 0,00251 | 2e-2 |
| 25 points | 0,9997 | 0,63975 | 0,25038 | 0,04186 | 0,01297 | 3e-3 |
| 40 points | 0,99998 | 0,63999 | 0,25003 | 0,04032 | 0,00546 | 3e-3 |
| 80 points | 1,00000 | 0,64000 | 0,25000 | 0,04000 | 0,00347 | 1e-4 |

Conclusions :

- `total_weights` et `form_factor` sont justes : ils convergent vers la valeur exacte.
- Avec 19 points, l'erreur est de 11 % à q = 4 bohr⁻¹ (sin θ/λ ≈ 0,6 Å⁻¹, valeur courante en diffraction), avec une partie imaginaire parasite de 0,02 pour un atome sphérique.
- Il faut 40 à 80 points radiaux pour des f_j précis aux grands q. Repères : q = 4 bohr⁻¹ correspond à sin θ/λ ≈ 0,60 Å⁻¹ ; q = 8 bohr⁻¹ à 1,20 Å⁻¹ (q = 4π sin θ/λ).
- Appliquer la règle de Becke pour r_m(H) ne change presque rien : avec 19 points, f(4) = 0,03376 et f(8) = 0,01401 ; avec 80 points, 0,04 et 0,00352. C'est le nombre de points qui compte.

## Moyenne sphérique

Avant la PR #29, `form_factor_spherical` moyennait `form_factor` sur 974 directions de Lebedev. Sur une densité 1s de H, cette moyenne et la formule exacte Σ_k W_k ρ(r_k) sin(q d_k)/(q d_k) donnaient les mêmes valeurs (0,999873 ; 0,885716 ; 0,639549 ; 0,250982 ; 0,046329 pour q = 0 ; 0,5 ; 1 ; 2 ; 4, avec 19 points radiaux), en 34 s contre 0,02 s.

Depuis la PR #29 (2026-12-14), `form_factor_spherical` utilise la formule exacte. Comparaison avec l'ancienne version sur les densités Multiwfn de l'époque (19 points radiaux) : écart maximal 8e-4 pour C et 5e-3 pour H, pour q de 0 à 8 bohr⁻¹. L'écart vient de l'ancienne version : 974 directions ne suffisent plus quand q × d_k est grand (la grille va jusqu'à environ 100 bohr).

Chaîne complète « fichier au format Multiwfn → `load_electronic_density` → `form_factor_spherical` », testée le 2026-12-14 sur des densités de Slater analytiques (19 points radiaux) : f(0) = Z à 1e-3 près, f(q) exact à 1e-3 près pour C, N, O jusqu'à q = 8 bohr⁻¹.

## Refontes du 2026-12-13

Chaque refonte a été comparée à une sauvegarde des résultats d'avant :

| refonte | écart |
|---|---|
| nouvelle signature de `becke_weights`, découpage par paquets | 0 |
| quadratures dans `becke_grid`, `total_weights` | 5e-10 en absolu sur des poids allant jusqu'à 2e4 (arrondi de `np.radians`) ; somme identique à 1e-16 |
| `parameters/`, nouvelle valeur du bohr | grille 3e-9 bohr, poids 1e-10 en relatif |
| table de rayons unique, retrait de pyscf, `n_iter` | 7e-12 |

## Validations du 2026-12-14 (`N_RADIAL = 60`, vraies densités Multiwfn)

- **`check_multiwfn_grid`** : 9/9 fichiers **OK** (`5.00e-08` bohr) + `urea_molecular_density.txt` (`5.00e-08` bohr).
- **`test_poids.py`** : 7/7 OK (`∫ ρ = 31.999991 / 32`, écart relatif `2.8e-7`).
- **Intégrales Multiwfn réelles (`total_weights`)** :
  - `∫ ρ_promolécule = 32.0000016` e⁻ (atomes isolés : C1 `6.000000`, O2 `7.999998`, N3/N6 `7.000001`, H4/H8 `0.999998`, H5/H7 `1.000003`) ;
  - `∫ ρ_moléculaire = 32.0000028` e⁻ ;
  - Charges de Hirshfeld : C1 `+0.1857`, O2 `-0.3413`, N3/N6 `-0.1654`, H4/H8 `+0.1254`, H5/H7 `+0.1178` (somme `0.0000`, symétrie $C_{2v}$ respectée à `1e-6`).
- **`diffusion_factors/test_calcul.py`** (7/7 OK sur $q \in [0, 9.6]\text{ bohr}^{-1}$) :
  - Analytique : C1/O2/N3/gaussienne `2.6e-7` à `3.2e-6` e⁻, H4 1s `8.6e-4` e⁻.
  - Friedel : `0.00` ; décalage de phase & module : `3.6e-14`.
  - Atomes isolés : `|f(0) - Z| <= 2.6e-6`, `|Im f| <= 1.2e-3`, isotropie C/N/H `<= 1.7e-3` (O2 présente une anisotropie `x` vs `y/z` de `2.9e-2` e⁻ due au ROHF de `examples/atomwfn/O .wfn`).
  - Waasmaier-Kirfel (1995) : écart max H `3.6e-3`, O `1.1e-2`, N `3.3e-2`, C `6.0e-2` e⁻ (écart attendu de la base 6-31G\*).
  - Hirshfeld : `|Im f(q_x)| <= 7.2e-17` (plan $x = 0$), asphéricité C1 `0.2465` e⁻, `|Im f_O2(q_z)| = 0.1354` e⁻, symétrie $C_{2v}$ `<= 2.2e-16`.
  - Reconstruction moléculaire `|Σ f_j^H exp(i q·R_j) - F_mol|` = `3.31e-10` (limite d'arrondi 10 chiffres Multiwfn).
