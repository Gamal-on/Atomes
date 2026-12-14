# Problèmes connus

État au 2026-12-14 (mis à jour sur la branche `test_intégration`).

## 1. Les densités Multiwfn sur l'ancienne grille (résolu le 2026-12-14)

`becke_grid/urea_grid_multiwfn.txt`, `multiwfn_data/Isolated_Densities/*.txt` et `multiwfn_data/urea_promolecule_density.txt` ont été regénérés le 2026-12-14 sur la grille actuelle (`N_RADIAL = 60`, `467 520` points), et la densité moléculaire `multiwfn_data/urea_molecular_density.txt` a été ajoutée (protocole détaillé dans `docs/architecture.md`).

- `python -m docs.agents.scripts.check_multiwfn_grid` affiche désormais **OK** pour tous les fichiers (`5.00e-08` bohr, précision d'arrondi Multiwfn).
- `extract_parameters/verify_grid.py` (`verify_density_grid`) est appelé par `main.py` après `generate_grid` pour empêcher toute régression silencieuse.
- Seuls les anciens exports de poids `multiwfn_data/Weights_Urea_Grid/*.txt` (non lus par `main.py`) datent encore de l'ancienne grille à 148 048 points.

## 2. pyscf (résolu le 2026-12-13)

pyscf était importé par `becke_grid.py` puis `poids.py`, mais absent de `pyproject.toml` et installé nulle part : `main.py` et pytest plantaient. Il a été retiré ; les rayons sont dans `parameters/grid.py`.

## 3. `hirshfeld_partitioning/calcul_densities.py` (résolu le 2026-12-14 dans PR #29)

- Corrigé dans PR #29 (`for atom in atom_dict.values():`, fonction typée, docstring courte, appelée par `main.py` sur `promolecule_density` en attendant le chargement de `molecular_density`).
- `if "name" == "__main__":` reste présent en bas du fichier mais sans impact.

## 4. Code mort et fichiers vides

- `becke_grid/basis_functions.py` importe `calcul.preparer_grille_et_poids`, qui n'existe plus.
- `becke_grid/fonction_ri(P).py` : script de Schrödinger 1D sans rapport avec le projet.
- `becke_grid/verif_lebedev.py`, `becke_grid/tests`, `tests/tests_grid` : fichiers vides.
- Copies des fichiers Lebedev dans `diffusion_factors/` : identiques à celles de `becke_grid/`, plus utilisées.

## 5. `structure_factor/experimental`

Fichier Python sans extension, qui commence par un bloc `'''` de brouillon.

## 6. `justfile`

La cible `partitionnement` appelle un module `partitionnement` qui n'existe pas.

## 7. `extract_parameters/extract_electronic_densities.py` (résolu le 2026-12-14)

- Fichier renommé depuis `extract_eletronic_densities.py` (import mis à jour dans `main.py`).
- Annotation corrigée (`filepath: str | Path, atom_dict: dict) -> dict`) et lecture d'en-tête passée à `readline()`.

## 8. Lancement des scripts et tri des imports (résolu pour `calcul.py`)

L'éditeur de Garance trie les imports et les place avant le bricolage `sys.path` (`atomes_dir`). Pour `calcul.py`, le bricolage a été supprimé (le fichier ne contient plus que des fonctions). `test_poids.py` et `graphe_poids.py` le gardent et fonctionnent encore. En cas de doute, lancer avec `python -m paquet.module` depuis la racine.

## 9. Ancienne erreur ruff

Le vieux code (`becke_grid.py` hors fonctions de grille, `form_factor`, tests, graphes, `residual_densities/`) a de nombreuses erreurs ruff. Ne pas les corriger sans demande.

## 10. Deux mailles différentes

Les scripts de `residual_densities/` et la sortie CRYSTAL14 (`FS Théorique + Phase.out`) utilisent a = b = 5,578 Å, c = 4,686 Å (123 K, Birkedal) ; le CIF du dépôt donne 5,661 / 4,712 Å. À trancher (decisions.md).

## 11. Légère anisotropie ROHF de `examples/atomwfn/O .wfn` (Multiwfn)

Dans le fichier `examples/atomwfn/O .wfn` fourni par Multiwfn (utilisé par le menu `5 → -1` pour les anciens comme les nouveaux fichiers), les trois orbitales 2p ont des occupations égales (4/3), mais le calcul ROHF a laissé l'orbitale $2p_x$ (`-0,547 Ha`) légèrement plus diffuse que $2p_y, 2p_z$ (`-0,173 Ha`). L'atome isolé O2 a donc une symétrie cylindrique (`y == z`) avec une anisotropie `x` vs `y/z` d'environ `0,029` e⁻ en $f(q)$ (C, N et H isolés sont sphériques). Pour des atomes de référence strictement sphériques, on pourra interpoler `examples/atmrad/*_0.rad` ultérieurement.
