# État du projet au 2026-12-13

Branche `integration_garance`, commit `cfd72ba` (« yip : integration ok »), issu de `dev1` au commit `686d8d4`.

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

- `python main.py` : lecture, grille, poids de Hirshfeld.
- `diffusion_factors/test_poids.py` : 7/7 ; `pytest tests` : 2/2.
- Les poids de Becke suivent exactement le papier (voir paper-vs-code.md et validation.md).
- `total_weights` + `form_factor` convergent vers les valeurs exactes sur des densités analytiques (validation.md).

## Ce qui ne va pas

- **Densités Multiwfn calculées sur une ancienne grille** : tout f_j calculé avec elles est faux (f(0) = 12,1 pour C au lieu de 6). Garance a décidé de regénérer les fichiers Multiwfn **plus tard** : d'abord rendre le code juste. Voir known-issues.md n° 1.
- **19 points radiaux sont insuffisants pour f_j aux grands q** (validation.md). À décider avant de regénérer les densités (decisions.md).

## Ce qui reste à faire

Dans l'ordre logique :

1. **`form_factor` et `form_factor_spherical`** : leur appliquer les règles de style (types, pas de commentaires) ; écrire la convention dans la docstring ; remplacer le contenu de `form_factor_spherical` par la formule exacte f(|q|) = Σ_k W_k ρ_j(r_k) sin(q r_k)/(q r_k), avec r_k = |r_k − R_j|, identique au résultat actuel mais 1000 fois plus rapide (0,02 s au lieu de 34 s) et qui n'a plus besoin de `dirs` ni `w_dirs`. Proposé, pas encore accepté.
2. **Déplacer `total_weights` dans `poids.py`** pour que `calcul.py` ne contienne que les intégrales (et n'importe plus `poids.py`). Proposé, pas de réponse.
3. **Choisir les paramètres** de la grille (decisions.md), notamment r_m de H et le nombre de points radiaux, puis regénérer les densités Multiwfn (procédure dans `docs/architecture.md`) et vérifier avec `python -m docs.agents.scripts.check_multiwfn_grid`.
4. **Densité moléculaire** : l'obtenir (Multiwfn) et la ranger dans `state.molecular_density` ; corriger et appeler `calcul_final_densities` pour avoir ρ_j^H = w_j^H × ρ_mol.
5. **Brancher l'intégration dans `main.py`** : `total_weights` → `state.grid.weights`, puis f_j pour chaque atome.
6. **Vecteurs q réels** : réflexions (h, k, l) du fichier .hkl, maille et conversion en bohr⁻¹ ; ranger maille et température dans `parameters/`.
7. **Facteur de structure de la maille** (positions des atomes, Debye-Waller), comparaison à l'expérience, cartes résiduelles.

Petits nettoyages possibles : supprimer les copies Lebedev de `diffusion_factors/` ; corriger les bugs mineurs de known-issues.md.
