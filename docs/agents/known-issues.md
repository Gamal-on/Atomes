# Problèmes connus

État au 2026-12-13. Rien de cette liste n'a été corrigé, sauf mention contraire.

## 1. Les densités Multiwfn ont été calculées sur une ancienne grille (important)

`becke_grid/urea_grid_multiwfn.txt` et tous les fichiers de `multiwfn_data/` (densités isolées, promolécule, poids exportés) datent de mai-juin 2026 (commits `12e01fc`, `4b3d61c`). Ils ont été produits par l'**ancien** `generate_grid` (alors `Grid/becke_grid.py`), qui :

- prenait r_m = 0,5 Å (0,945 bohr) pour **tous** les éléments ;
- passait φ et θ **en degrés** à sin/cos, sans conversion en radians (bug) ;
- convertissait les centres bohr → Å → bohr ;
- générait 20 couches radiales puis coupait à 50 bohr à l'export, ce qui retirait la première couche (d'où 19 couches, à 41,59 bohr au plus).

Écart maximal avec la grille actuelle : **146 bohr**. Le nombre de points (148 048) est le même, ce qui masque le problème : `tests/test_partitioning.py` ne le détecte pas.

Conséquence : tout calcul qui combine ces densités avec la grille actuelle est faux. Exemple : f_j(0) devrait valoir Z, on obtient C1 12,1074 ; O2 16,8355 ; N3 12,4389 ; H4 1,0897 ; H5 2,0477 ; N6 12,4532 ; H7 2,0699 ; H8 1,0895.

Vérification : `python -m docs.agents.scripts.check_multiwfn_grid` (affiche FAUX pour chaque fichier tant que ce n'est pas réglé).

Correction : choisir les paramètres de grille (decisions.md), puis suivre la procédure de `docs/architecture.md` (générer la grille, l'exporter avec `export_grid_for_multiwfn`, refaire tourner Multiwfn pour chaque atome isolé et pour la promolécule, remplacer les fichiers). Décision de Garance le 2026-12-13 : à faire plus tard, le code d'abord.

## 2. pyscf (résolu le 2026-12-13)

pyscf était importé par `becke_grid.py` puis `poids.py`, mais absent de `pyproject.toml` et installé nulle part : `main.py` et pytest plantaient. Il a été retiré ; les rayons sont dans `parameters/grid.py`.

## 3. `hirshfeld_partitioning/calcul_densities.py`

- `for atom in atom_dict.items()` itère sur des tuples (clé, valeur) : il faut `.values()`.
- `if "name" == "__main__":` n'est jamais vrai (il faudrait `__name__`).
- La fonction n'est pas appelée par `main.py` (`molecular_density` n'existe pas encore).

## 4. Code mort et fichiers vides

- `becke_grid/basis_functions.py` importe `calcul.preparer_grille_et_poids`, qui n'existe plus.
- `becke_grid/fonction_ri(P).py` : script de Schrödinger 1D sans rapport avec le projet.
- `becke_grid/verif_lebedev.py`, `becke_grid/tests`, `tests/tests_grid` : fichiers vides.
- Copies des fichiers Lebedev dans `diffusion_factors/` : identiques à celles de `becke_grid/`, plus utilisées.

## 5. `structure_factor/experimental`

Fichier Python sans extension, qui commence par un bloc `'''` de brouillon.

## 6. `justfile`

La cible `partitionnement` appelle un module `partitionnement` qui n'existe pas.

## 7. `extract_parameters/extract_eletronic_densities.py`

- Faute de frappe dans le nom du fichier (« eletronic »).
- Annotation de retour `-> None` fausse : la fonction renvoie `atom_dict`.

## 8. Lancement des scripts et tri des imports (résolu pour `calcul.py`)

L'éditeur de Garance trie les imports et les place avant le bricolage `sys.path` (`atomes_dir`). Pour `calcul.py`, le bricolage a été supprimé (le fichier ne contient plus que des fonctions). `test_poids.py` et `graphe_poids.py` le gardent et fonctionnent encore. En cas de doute, lancer avec `python -m paquet.module` depuis la racine.

## 9. Ancienne erreur ruff

Le vieux code (`becke_grid.py` hors fonctions de grille, `form_factor`, tests, graphes, `residual_densities/`) a de nombreuses erreurs ruff. Ne pas les corriger sans demande.

## 10. Deux mailles différentes

Les scripts de `residual_densities/` utilisent a = b = 5,578 Å, c = 4,686 Å (123 K) ; le CIF du dépôt donne 5,661 / 4,712 Å. À trancher (decisions.md).
