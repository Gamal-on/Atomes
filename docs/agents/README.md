# Documentation pour les agents

Ce dossier rassemble tout ce qu'un agent (Claude ou autre) doit savoir avant de travailler sur ATOMES. Il complète [`docs/architecture.md`](../architecture.md), qui décrit le pipeline pour les humains, et le [README](../../README.md).

Notes rédigées le 2026-12-13 (séance avec Garance sur `integration_garance`, commit `cfd72ba`) et mises à jour le 2026-12-14 (PR #29 `main_state` avec Garance, puis séance avec Damien sur `test_intégration`, commit `9a3f082`). Avant de vous fier à un nom de fichier, de fonction ou à une valeur cités ici, vérifiez qu'ils existent encore.

## Ordre de lecture

| fichier | contenu | à lire |
|---|---|---|
| [rules.md](rules.md) | règles de travail : style de code, organisation des modules, paramètres, git, ce qu'il faut demander avant d'agir | **toujours, en premier** |
| [project.md](project.md) | but scientifique, pipeline, dossiers, signatures des fonctions, formats de données, équipe | toujours |
| [status.md](status.md) | état au 2026-12-14 : ce qui marche, ce qui reste à faire, propositions en attente | toujours |
| [known-issues.md](known-issues.md) | bugs et incohérences connus (le décalage grille/densités Multiwfn est résolu depuis le 2026-12-14) | avant de toucher aux données ou de conclure qu'un résultat est faux |
| [decisions.md](decisions.md) | paramètres à choisir (grille, Hirshfeld, f_j, cristal, unités) et décisions déjà prises | avant de changer un paramètre |
| [becke-1988.md](becke-1988.md) | résumé détaillé du papier de Becke (équations, paramètres, tableaux de validation) | avant de toucher à la grille ou aux poids |
| [paper-vs-code.md](paper-vs-code.md) | correspondance entre le papier et le code, écarts connus | avant de toucher à la grille ou aux poids |
| [validation.md](validation.md) | vérifications numériques faites, chiffres de référence, comment les reproduire | avant de modifier un calcul, et après |
| [scripts/](scripts/) | scripts de vérification à lancer depuis la racine | voir validation.md |

## L'essentiel en dix lignes

1. Le projet reconstruit le facteur de structure de l'urée à partir de facteurs de diffusion atomiques (partition de Hirshfeld, intégration sur une grille de Becke).
2. Unités atomiques partout (bohr, e/bohr³). Les constantes et tous les paramètres à choisir sont dans `parameters/`.
3. Seul `main.py` assemble les modules et écrit dans l'état (`state.py`). Les modules ne s'importent pas entre eux et reçoivent tout en arguments.
4. Code : pas de commentaires, docstrings courtes, fonctions typées.
5. Les densités Multiwfn de `multiwfn_data/` ont été regénérées le 2026-12-14 sur la grille actuelle (`N_RADIAL = 60`, `467 520` points, écart max `5.00e-08` bohr), incluant la densité moléculaire `urea_molecular_density.txt`. `main.py` vérifie l'alignement des coordonnées via `verify_density_grid`.
6. Les fonctions de grille, de poids et de facteurs de diffusion sont validées à la fois sur des cas analytiques et sur les vraies densités Multiwfn de l'urée (`test_poids.py` 7/7 et `test_calcul.py` 7/7, voir validation.md). `main.py` calcule les f_j(\|q\|) moyennés sur les directions ; la densité moléculaire n'y est pas encore branchée (les atomes de Hirshfeld viennent de la promolécule).
7. `N_RADIAL` est fixé à `60` dans `parameters/grid.py` pour couvrir avec précision la résolution réelle des données de l'urée jusqu'à $q_{\max} = 9.59\text{ bohr}^{-1}$ ($\sin\theta/\lambda = 1.44\text{ \AA}^{-1}$).
8. Le code est écrit à plusieurs : demander avant de modifier le code d'un collègue, expliquer depuis le début ce que fait un morceau avant de proposer de le changer.
9. Répondre en français.
10. Pas de pyscf : il a été retiré du projet.
