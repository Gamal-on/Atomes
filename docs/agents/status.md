# État du projet au 2026-12-14

Branche `dev1`, commit `9a3f082` : PR #29 `main_state` (Garance) fusionnée, puis commit de Damien (branche `test_intégration`).

## Ce qui a été fait le 2026-12-14 : PR #29 (Garance)

1. **Partie 4 de `main.py`, « Scattering factors »** : `total_weights` → `state.grid.weights` ; ∫ρ de chaque atome isolé et de la promolécule (`atom_dict[n]['n_electrons']`, `state.promolecule_n_electrons`) ; grille de q et f_j(|q|) de chaque atome de Hirshfeld (`atom_dict[n]['form_factor']`). Partie 5 « Debye-Waller factors and structure factors » : titre seul, à écrire.
2. **`state.py`** : `Grid.r_m`, `Grid.becke_n_iter`, classe `QGrid(norms, vectors=None)` rangée dans `ProjectState.q_grid`, `ProjectState.promolecule_n_electrons` ; docstring de `atom_dict` complétée (`rho_weighted`, `n_electrons`, `form_factor`).
3. **`parameters/q_grid.py`** : `Q_MAX = 10.0` bohr⁻¹, `N_Q = 201`.
4. **`form_factor_spherical`** réécrite avec la moyenne exacte sur les directions (sinc) : environ 1000 fois plus rapide, n'a plus besoin de `dirs` ni `w_dirs` (validation.md).
5. **`calcul_final_densities`** corrigée (`.values()`, typée) et appelée à l'étape 3, avec la promolécule en attendant ρ_mol.

## Ce qui a été fait le 2026-12-14 : commit `9a3f082` (Damien)

1. **`extract_parameters/`** : renommage `extract_eletronic_densities.py` → `extract_electronic_densities.py` (import mis à jour dans `main.py`), correction de la signature (`filepath: str | Path, atom_dict: dict) -> dict`) et lecture de l'en-tête par `readline()` ; suppression du `readlines()` inutile dans `extract_promolecule_density.py` ; ajout de `extract_parameters/verify_grid.py` (`verify_density_grid`, via `pandas.read_csv`), appelé dans `main.py` après `generate_grid` pour contrôler les 10 fichiers Multiwfn.
2. **Grille `N_RADIAL = 60`** : passage de `19` à `60` pour H, C, N, O dans `parameters/grid.py` (`467 520` points au total), dimensionné sur le $q_{\max} = 9.59\text{ bohr}^{-1}$ réel de `experimental_data/FS expérimentaux.hkl`.
3. **Regénération des densités Multiwfn** : export de la nouvelle grille dans `becke_grid/urea_grid_multiwfn.txt`, puis recalcul avec Multiwfn (`examples/atomwfn` + `urea.txt`) des 8 fichiers de `multiwfn_data/Isolated_Densities/`, de `urea_promolecule_density.txt` et ajout de la densité moléculaire `urea_molecular_density.txt`. Protocole exact documenté dans `docs/architecture.md`. `check_multiwfn_grid` passe à `5.00e-08` bohr sur tous les fichiers ; intégrales de charge = `32.000002` e⁻ (promolécule) et `32.000003` e⁻ (molécule).
4. **Tests des facteurs de diffusion** : ajout de `diffusion_factors/test_calcul.py` (7/7 tests réussis sur $q \in [0, 9.6]\text{ bohr}^{-1}$ : transformées analytiques, Friedel, décalage de phase, isotropie/réalité isolée, comparaison Waasmaier-Kirfel, asphéricité Hirshfeld + symétrie $C_{2v}$, et reconstruction moléculaire à `3.31e-10`).

## Ce qui a été fait le 2026-12-13

Toutes ces refontes ont été vérifiées : résultats identiques avant et après (écarts entre 0 et 1e-10).

1. **`poids.py`** : n'importe plus `becke_grid` ; signature `becke_weights(points, centers, radii, n_iter, chunk=None)` (les rayons remplacent `Z` et `adjust`) ; découpage par paquets possible (`chunk`) ; fonction `size_adjustment` ; style du projet (types, docstrings courtes, pas de commentaires).
2. **Quadratures déplacées dans `becke_grid`** : `lebedev`, `gauss_chebyshev`, `radial_grid` ; `generate_grid` renvoie aussi `quadrature_weights` (champ `Grid.quadrature_weights` dans `state.py`). `total_weights` ne recalcule plus rien et accepte un nombre de points différent par atome.
3. **Dossier `parameters/`** : `constants.py` (bohr CODATA 2018, qui remplace deux valeurs incohérentes) et `grid.py` (rayons, ordre de Lebedev, n_radial et r_m par élément, `BECKE_N_ITER`). `generate_grid(atom_dict, r_m, n_radial, lebedev_order)` ; la variable globale `rm` a disparu.
4. **Une seule table de rayons** (`BRAGG_SLATER_RADII_ANGSTROM`) pour r_m et pour les poids de Becke ; **pyscf retiré**.
5. **`n_iter` choisi dans `parameters/`** et transmis par `total_weights(..., radii, n_iter)`.
6. **`Calculs/` renommé `diffusion_factors/`** par Garance ; démonstration `__main__` et bricolage `sys.path` retirés de `calcul.py`.
7. Documentation mise à jour (`docs/architecture.md`, README) ; création de ce dossier et de `AGENTS.md`.

## Ce qui fonctionne

- `python main.py` (environ 25 s, 1,2 Go) : lecture, grille (`N_RADIAL = 60`, `467 520` points), vérification des coordonnées des 10 fichiers Multiwfn (`verify_density_grid`), poids de Hirshfeld, `calcul_final_densities`, `total_weights`, `form_factor_spherical` (`np.sinc`) sur `parameters/q_grid.py` (`Q_MAX = 10.0`, `N_Q = 201`) et affichage de `n_electrons` et `f(0)` : Z à 1e-5 près pour chaque atome, 32,00000 pour la promolécule.
- `diffusion_factors/test_poids.py` : 7/7 (`∫ ρ = 31.999991 / 32`, écart `2.8e-7`).
- `diffusion_factors/test_calcul.py` : 7/7 sur les densités analytiques et les vraies densités Multiwfn de l'urée jusqu'à $q = 9.6\text{ bohr}^{-1}$.
- `python -m docs.agents.scripts.check_multiwfn_grid` : 9/9 OK (`5.00e-08` bohr) + `urea_molecular_density.txt` OK.
- `tests/test_partitioning.py` : 2/2.
- `uv run pytest` : 16/16 (environ 45 s, dont 25 s pour exécuter `main.py`).

## Ce qui ne va pas / limites connues

- `main.py` passe encore `state.promolecule_density` à `calcul_final_densities` (`state.molecular_density` n'est pas encore chargé depuis `urea_molecular_density.txt`).
- Dans `examples/atomwfn/O .wfn` de Multiwfn, l'atome d'oxygène isolé présente une légère anisotropie ROHF (`x` vs `y/z`, `0.029` e⁻ en $f(q)$), déjà présente dans les anciens fichiers (voir known-issues.md).
- `multiwfn_data/Weights_Urea_Grid/` contient d'anciens exports de poids de Hirshfeld (148 048 points, non lus par `main.py`).

## Ce qui reste à faire

Dans l'ordre logique :

1. **`form_factor`** : lui appliquer les règles de style (`form_factor_spherical` a déjà été réécrite en `np.sinc` et typée dans PR #29).
2. **Déplacer `total_weights` dans `poids.py`** pour que `calcul.py` ne contienne que les intégrales (et n'importe plus `poids.py`). Proposé, pas de réponse.
3. **Brancher `urea_molecular_density.txt` dans `main.py`** : charger `state.molecular_density` et le passer à `calcul_final_densities` pour obtenir les vrais atomes de Hirshfeld `ρ_j^H = w_j^H × ρ_mol`.
4. **Vecteurs q réels** : réflexions (h, k, l) de `FS expérimentaux.hkl` (1 045 réflexions, $q_{\max} = 9.59\text{ bohr}^{-1}$), maille 123 K (`5.578 / 4.686 Å`) convertie en bohr⁻¹, et rotation du repère moléculaire (`urea.txt`) vers les orientations cristallines des molécules A et B dans `P -4 2₁ m`. À ranger dans `state.q_grid.vectors`. À décider : interpoler la courbe sphérique f_j(\|q\|) en \|G_hkl\|, ou calculer f_j(G_hkl) avec `form_factor` (vectoriel, complexe). Le vectoriel est nécessaire pour garder l'asphéricité des atomes de Hirshfeld, qui est ce qu'on cherche dans les cartes résiduelles.
5. **Partie 5 de `main.py`** : facteur de structure de la maille (positions des atomes, Debye-Waller), comparaison à l'expérience, cartes résiduelles.

Petits nettoyages possibles : supprimer les copies Lebedev de `diffusion_factors/` ; corriger les bugs mineurs de known-issues.md.
