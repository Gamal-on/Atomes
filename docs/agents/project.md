# Le projet ATOMES

## But scientifique

Reconstruire le **facteur de structure** (diffraction des rayons X) de l'urée cristalline, CO(NH₂)₂, à partir de contributions atomiques :

1. **Partition de Hirshfeld** : la densité électronique de la molécule est répartie entre les atomes. Poids de l'atome j au point r : w_j(r) = ρ_j^isolé(r) / ρ_promolécule(r), où la promolécule est la somme des densités des atomes isolés. Densité de l'atome j : ρ_j^H = w_j × ρ_mol.
2. **Intégration numérique sur une grille multicentrique de Becke** (Becke, J. Chem. Phys. 88, 2547, 1988 ; voir becke-1988.md).
3. **Facteurs de diffusion atomiques** : f_j(q) = ∫ ρ_j^H(r) e^{i q·(r − R_j)} d³r.
4. **Facteur de structure de la maille** : F(hkl) = Σ_j f_j(q) e^{i q·R_j} × (Debye-Waller), comparé aux facteurs expérimentaux et théoriques, puis cartes de densité résiduelle.

Les étapes 1 à 3 sont codées et appelées par `main.py` (f_j moyennés sur les directions de q, voir plus bas). L'étape 4 n'existe qu'en brouillon (`structure_factor/experimental`) et dans les scripts autonomes de `residual_densities/`.

### Comment l'intégrale de f_j se découpe

Deux partitions différentes interviennent ; ne pas les confondre :

- **Hirshfeld** (indice j) : partition *physique*, qui définit la densité de l'atome j.
- **Becke** (indice n) : partition *numérique*, qui découpe l'intégrale pour pouvoir l'évaluer avec une grille sphérique centrée sur chaque noyau.

```
f_j(q) = Σ_n I_n
I_n    = Σ_{k ∈ grille de n}  w_rad(r_k) · w_ang(k) · w_n^Becke(r_k) · ρ_j^H(r_k) · e^{i q·(r_k − R_j)}
```

Chaque f_j se calcule donc sur les grilles de **tous** les atomes n. Dans le code, `total_weights` regroupe les trois poids en un tableau W, et `form_factor` fait la somme sur n et k en un seul produit scalaire.

Tant que la densité moléculaire est celle de la promolécule, ρ_j^H est exactement la densité de l'atome isolé. Avec une vraie densité moléculaire, il faut passer w_j^H × ρ_mol, et non w_j × ρ_j^isolé (ce qui compterait le poids deux fois).

## Pipeline (`main.py`)

```
multiwfn_data/ ──► 1. extract_parameters ──► 2. becke_grid ──► 3. hirshfeld_partitioning ──► 4. diffusion_factors ──► (5. Debye-Waller et facteurs de structure, à faire)
                    lit géométrie et          grille, poids de    poids et densités           poids d'intégration,
                    densités                  quadrature,         de Hirshfeld                f_j(|q|)
                                              vérification
```

Numérotation des parties de `main.py` (choix de Garance, 2026-12-14) : la partie 4 regroupe tout ce qui mène aux facteurs de diffusion ; la partie 5 sera celle de Debye-Waller et des facteurs de structure.

Durée de `python main.py` : environ 25 s et 1,2 Go de mémoire avec 467 520 points. `conftest.py` exécute `main.py`, donc `uv run pytest` prend environ 45 s.

| étape | appel dans `main.py` | écrit dans `state` |
|---|---|---|
| 1 | `extract_centers_atoms("multiwfn_data/urea.txt")` | `centers`, `atom_dict` (`element`, `Z`, `center`) |
| 1 | `load_electronic_density(fichier, atom_dict)` pour chaque fichier de `multiwfn_data/Isolated_Densities/` | `atom_dict[n]['rho']` |
| 1 | `load_density_promolecule("multiwfn_data/urea_promolecule_density.txt")` | `promolecule_density` |
| 2 | `generate_grid(atom_dict, R_M, N_RADIAL, LEBEDEV_ORDER)` (valeurs de `parameters/grid.py`) | `grid` : `points`, `cart_array`, `quadrature_weights`, `n_radial`, `r_m`, `lebedev_order` |
| 2 | `verify_density_grid(fichier, state.grid.points)` pour les 10 fichiers Multiwfn | lève `ValueError` en cas de décalage de grille |
| 3 | `hirshfeld_weight(atom_dict, promolecule_density)` | `atom_dict[n]['hirshfeld_weight']` |
| 3 | `calcul_final_densities(atom_dict, promolecule_density)` (la densité moléculaire n'est pas encore chargée) | `atom_dict[n]['rho_weighted']` (aujourd'hui égal à `rho`) |
| 4 | `total_weights(cart_array, quadrature_weights, centers, radii, BECKE_N_ITER)`, rayons tirés de `BRAGG_SLATER_RADII_ANGSTROM` | `grid.weights`, `grid.becke_n_iter` |
| 4 | `grid.weights @ rho` pour chaque atome et pour la promolécule | `atom_dict[n]['n_electrons']`, `promolecule_n_electrons` |
| 4 | `QGrid(norms=np.linspace(0, Q_MAX, N_Q))` (valeurs de `parameters/q_grid.py`) | `q_grid` |
| 4 | `form_factor_spherical(rho_weighted, center, grid.points, grid.weights, q_grid.norms)` pour chaque atome | `atom_dict[n]['form_factor']` (N_q,), réel, aligné sur `q_grid.norms` |

`python main.py` affiche pour chaque atome ∫ρ et f(0), qui doivent valoir Z, et ∫ρ_promolécule (32).

Champs de `ProjectState` pas encore remplis : `molecular_density` (le fichier `multiwfn_data/urea_molecular_density.txt` existe et est vérifié par `verify_density_grid`, mais `main.py` ne le charge pas) et `q_grid.vectors` (vecteurs q des réflexions, pour la partie 5).

## Dossiers et fonctions

### `parameters/`

| fichier | contenu |
|---|---|
| `constants.py` | `BOHR_TO_ANGSTROM = 0.529177210903` (CODATA 2018), `ANGSTROM_TO_BOHR = 1 / BOHR_TO_ANGSTROM` |
| `grid.py` | `BRAGG_SLATER_RADII_ANGSTROM = {'H': 0.35, 'C': 0.70, 'N': 0.65, 'O': 0.60}`, `LEBEDEV_ORDER = 53`, `BECKE_N_ITER = 3`, `N_RADIAL = {'H': 60, 'C': 60, 'N': 60, 'O': 60}`, `R_M = {élément: 0.5 × rayon × ANGSTROM_TO_BOHR}` |
| `q_grid.py` | `Q_MAX = 10.0` bohr⁻¹ (les réflexions du .hkl vont jusqu'à 9,59), `N_Q = 201` : les \|q\| où sont calculés les f_j |

Valeurs de `R_M` (bohr) : H 0,3307 ; C 0,6614 ; N 0,6142 ; O 0,5669. Pas de `__init__.py` (aucun dossier du projet n'en a ; ce sont des paquets d'espace de noms).

### `extract_parameters/` : lecture des fichiers Multiwfn

| fonction | entrée | sortie |
|---|---|---|
| `extract_centers_atoms(file_path)` | `urea.txt` (lignes `C 1 (CENTRE 1) x y z CHARGE = 6.0`) | `centers` (N_atomes, 3) en bohr, `atom_dict = {num: {'element', 'Z', 'center'}}` |
| `load_electronic_density(filepath, atom_dict)` | fichier de densité d'un atome isolé | `atom_dict` avec `'rho'` (N_points,) ajouté à l'atome lu dans l'en-tête |
| `load_density_promolecule(filepath)` | fichier de densité de la promolécule | (N_points,) |
| `verify_density_grid(filepath, grid, tol=1e-5)` | fichier Multiwfn et `grid` (`(N_points, 3)` en bohr) | `None` (lève `ValueError` si taille ou coordonnées `(x, y, z)` divergent au-delà de `tol`) |

Format des fichiers de densité : une ligne d'en-tête (`C  1` pour un atome, ou le nombre de points pour la promolécule), puis une ligne `x y z valeur` par point. Les fonctions `load_*` ne lisent que la dernière colonne ; `verify_density_grid` compare les coordonnées à la grille. L'atome est identifié par l'en-tête, pas par le nom du fichier.

### `becke_grid/becke_grid.py` : grille et quadratures

| fonction | sortie |
|---|---|
| `lebedev(lebedev_order)` | directions unitaires (n_ang, 3) et poids (n_ang,) de somme 4π, lus dans `becke_grid/lebedev_{ordre}.txt` |
| `gauss_chebyshev(n)` | x_i = cos(iπ/(n+1)) et w_i = π/(n+1)·sin(iπ/(n+1)), pour ∫ f dx sur [-1, 1] |
| `radial_grid(n_radial, r_m)` | r_i = r_m(1+x_i)/(1−x_i) et poids w_i · 2r_m/(1−x_i)² · r_i² (facteur r² inclus) |
| `generate_grid(atom_dict, r_m, n_radial, lebedev_order)` | `cart_array = {num: (n_points_atome, 3)}`, `grid` (N, 3) en bohr, `quadrature_weights` (N,) = w_rad × w_ang ; `r_m` et `n_radial` sont des dictionnaires par élément |
| `export_grid_for_multiwfn(grid, output_path)` | fichier texte lu par Multiwfn (nombre de points, puis `x y z` par ligne) |

Ordre des points : atomes dans l'ordre de `atom_dict`, puis couche par couche (point k d'un atome : couche k // n_ang, direction k % n_ang). La couche 0 est la **plus éloignée** du noyau (x_1 proche de 1). `np.concatenate(list(cart_array.values()))` redonne `grid`.

Fichiers Lebedev : colonnes φ, θ **en degrés**, poids de somme 1. Ordres disponibles : 7, 15, 29, 53, 101 (26, 86, 302, 974, 3470 directions). Des copies inutilisées existent aussi dans `diffusion_factors/`.

Pour l'urée avec les paramètres actuels : 60 × 974 = 58 440 points par atome, 467 520 au total.

Autres fichiers : `urea_grid_multiwfn.txt` (grille actuelle exportée pour Multiwfn), `basis_functions.py` (code mort), `fonction_ri(P).py` (script de Schrödinger 1D sans rapport), `verif_lebedev.py` et `tests` (vides).

### `hirshfeld_partitioning/`

| fonction | rôle |
|---|---|
| `hirshfeld_weight(atom_dict, density_promolecule)` | ajoute `'hirshfeld_weight'` = ρ_isolé / ρ_promolécule (0 là où la promolécule est nulle) |
| `calcul_final_densities(atom_dict, electronic_density)` | ajoute `'rho_weighted'` = w × electronic_density ; appelée par `main.py` avec la promolécule tant que ρ_mol n'est pas chargée |
| `export_hirshfeld_weights(...)`, `plot_weight(grid, atom_dict)` | export texte et graphe 3D interactif |

### `diffusion_factors/` (anciennement `Calculs/`, renommé le 2026-12-13)

| fonction | fichier | rôle |
|---|---|---|
| `p(nu)` | `poids.py` | polynôme de Becke 3ν/2 − ν³/2 (éq. 19) |
| `size_adjustment(radii)` | `poids.py` | paramètres a_ij de l'Annexe (A3-A6), bornés à ±½ |
| `becke_weights(points, centers, radii, n_iter, chunk=None)` | `poids.py` | poids de Becke (M, N), w[A, n] = poids de l'atome A au point n ; `radii=None` : pas d'ajustement de taille |
| `total_weights(cart_array, quadrature_weights, centers, radii, n_iter)` | `calcul.py` | W = w_quad × w_Becke de l'atome auquel appartient chaque point ; accepte un nombre de points différent par atome |
| `form_factor(rho_j, center_j, grid, w_tot, q_vectors, chunk=32)` | `calcul.py` | f_j(q) complexe pour des q (K, 3) en bohr⁻¹, 2π inclus, phase par rapport à R_j |
| `form_factor_spherical(rho_j, center_j, points, weights, q_norms, chunk=16)` | `calcul.py` | moyenne exacte de f_j sur les directions de q : Σ_k W_k ρ_j(r_k) sin(q d_k)/(q d_k), d_k = \|r_k − R_j\| ; réel, (N_q,) ; environ 2 s par atome pour 201 valeurs de q et 467 520 points (les 8 atomes font l'essentiel des 25 s de `main.py`) |

Scripts du dossier : `test_poids.py` (7 vérifications de poids), `test_calcul.py` (7 vérifications sur `form_factor` avec les vraies densités Multiwfn et des cas analytiques, lançable avec pytest ou python) et `graphe_poids.py` (6 graphes). Ils gardent un ajout de la racine à `sys.path` pour pouvoir être lancés directement avec `python diffusion_factors/xxx.py`.

`becke_weights` crée des tableaux (M, M, N) : 240 Mo chacun pour l'urée entière avec 467 520 points (d'où le pic de 1,2 Go de `main.py`). Utiliser `chunk` pour de plus gros systèmes.

### `residual_densities/` (Damien)

Scripts autonomes, non appelés par `main.py`, aux noms avec espaces et accents :

| script | lit | produit |
|---|---|---|
| `Importation facteur de structure expérimentaux.py` | `FS expérimentaux.hkl` | `FS_expérimentaux_dict.py` : \|F\|² et écart-type par (h, k, l) |
| `Importation facteur de structure théorique et phases.py` | `FS Théorique + Phase.out` (CRYSTAL14) | `FS_théorique_dynamique_dict.py`, `FS_théorique_statique_dict.py` : parties réelle et imaginaire, phase |
| `Calcul 3D Grid.py` | les dictionnaires | `delta_rho_flat.npz` (Δρ par transformée de Fourier) |
| `Plot 3D.py` | `delta_rho_flat.npz` | carte 3D interactive |
| `Calcul 2D + Plot.py` | les dictionnaires | Δρ dans un plan, molécule A ou B |

Maille écrite en dur dans ces scripts : a = b = 5,578 Å, c = 4,686 Å (123 K). Le CIF `experimental_data/urea_pack.cif` donne une autre maille : 5,661 / 4,712 Å, groupe d'espace P -4 2₁ m, 2 molécules par maille.

### `structure_factor/experimental`

Fichier Python sans extension, en brouillon : F(G) = Σ_j f_j e^{−GᵀB_jG} e^{iG·r_j}, avec les U_ij de Birkedal à 123 K (C, O, N, deux types de H), convertis en bohr² (facteur 3,57106 ≈ 1/0,529²). Commence par un bloc `'''` de notes.

### Données

| dossier | contenu |
|---|---|
| `multiwfn_data/urea.txt` | géométrie de l'urée (sortie Multiwfn) : C1 O2 N3 H4 H5 N6 H7 H8, molécule plane dans le plan x = 0, coordonnées en bohr |
| `multiwfn_data/Isolated_Densities/` | densité de chaque atome isolé sur la grille actuelle (`N_RADIAL = 60`, `467 520` points), un fichier par atome |
| `multiwfn_data/urea_promolecule_density.txt` | densité de la promolécule (même grille `N_RADIAL = 60`) |
| `multiwfn_data/urea_molecular_density.txt` | densité électronique moléculaire $\rho_{\text{mol}}$ calculée sur `urea.txt` (même grille `N_RADIAL = 60`) |
| `multiwfn_data/Weights_Urea_Grid/`, `Weights_Urea_BI/` | poids de Hirshfeld exportés (texte et .cub) ; ceux de `Weights_Urea_Grid/` sont sur l'**ancienne** grille (148 048 points) et ne sont pas lus |
| `experimental_data/` | facteurs de structure expérimentaux (.hkl), théoriques et phases (sortie CRYSTAL14), structure cristalline (.cif) |

Multiwfn n'est pas appelé par le code : il calcule les densités sur la liste de points exportée par `export_grid_for_multiwfn`, et ses fichiers sont copiés dans `multiwfn_data/`. Le k-ième point de la grille doit correspondre à la k-ième valeur de chaque fichier.

## Conventions

- **Unités atomiques** : bohr, e/bohr³, q en bohr⁻¹. Conversion d'unités uniquement par `parameters/constants.py`.
- Atomes identifiés par leur numéro Multiwfn (1, 2, …) ; toute donnée par atome est dans `atom_dict[num]`.
- Convention des facteurs de diffusion : e^{+i q·(r − R_j)}, 2π inclus dans q. Le futur facteur de structure doit utiliser la même convention (q = 2π(h a* + k b* + l c*) avec a* sans 2π, converti en bohr⁻¹).
- Outillage : Python 3.12, uv, just, ruff, ty, pytest. `conftest.py` exécute `main.py` et fournit `atom_dict` aux tests de `tests/`.

## Équipe

D'après les commits et les branches :

- **GamalOn** (propriétaire du dépôt GitHub) : grille, refontes, documentation.
- **Yann Chalmette**, qui commite sous le nom « zzzzzzzzzzzzzzzzz » : poids d'intégration (`diffusion_factors/`), rayons de Bragg-Slater par élément.
- **Damien** (DamienBoyaval) : `residual_densities/` ; le 2026-12-14, `N_RADIAL = 60`, regénération des densités Multiwfn et densité moléculaire, `verify_grid.py`, `test_calcul.py` (commit `9a3f082`).
- **Mathilde** : branches à son nom.
- **Garance** : intégration (PR #28 `integration_garance`, refontes du 2026-12-13 dont sont issues ces notes ; PR #29 `main_state`, partie 4 de `main.py`, le 2026-12-14).

Historique récent : PR #26 `becke` (grille de Becke) et PR #27 `poids_integration` (poids), le 2026-12-07 ; le 2026-11-29, passage à des rayons de Bragg-Slater par élément ; le 2026-12-13, commit `cfd72ba` « yip : integration ok » (refontes décrites dans status.md) ; le 2026-12-14, PR #28 et #29 fusionnées dans `dev1`, puis commit `9a3f082` de Damien.
