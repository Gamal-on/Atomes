# Règles de travail

Ces règles ont été données par Garance pendant la séance du 2026-12-13. Elles valent pour tout code écrit par un agent dans ce dépôt.

## Langue

- Répondre en français. L'équipe est francophone.
- La documentation pour les humains (`README.md`, `docs/architecture.md`) est en anglais. Les docstrings du code récent sont en français. Garder la langue du fichier qu'on modifie.

## Style de code

- **Pas de commentaires** (`#`). Seule la docstring de chaque fonction explique.
- **Docstrings courtes** : une ligne, ou quelques lignes au plus. Pas de longs blocs « Arguments / Retourne » ; ne détailler que les arguments qui ne sont pas évidents (formes de tableaux, unités, conventions).
- **Typer toutes les fonctions** : arguments et retour (`np.ndarray`, `list[int]`, `dict[str, float]`, `int | None`…).
- Code clair et lisible par un humain. Plutôt que d'expliquer un bloc par un commentaire, en faire une petite fonction au nom explicite (exemple : `size_adjustment` dans `diffusion_factors/poids.py`).
- Garder des caractères ASCII pour les symboles dans les docstrings et chaînes : ruff (règles RUF001-RUF003) refuse ν, −, ×, etc. Les lettres accentuées sont acceptées.
- Respecter ruff (`ruff.toml`, longueur de ligne 88) sur le code qu'on écrit. Le vieux code a déjà beaucoup d'erreurs ruff : ne pas les corriger sans qu'on le demande.

## Organisation des modules

- **Un dossier = une tâche** : `extract_parameters/` (lecture), `becke_grid/` (grille et quadratures), `hirshfeld_partitioning/` (poids de Hirshfeld), `diffusion_factors/` (poids de Becke, intégration, facteurs de diffusion), `parameters/` (constantes et choix).
- **Pas d'import entre les modules du projet.** Une fonction reçoit en arguments tout ce dont elle a besoin ; elle ne va pas chercher une valeur dans un autre dossier. Exception à l'intérieur d'un même dossier (`diffusion_factors/calcul.py` importe `diffusion_factors/poids.py`).
- **Seul `main.py` assemble** les modules et écrit dans l'état partagé `ProjectState` (`state.py`).
- Les scripts (tests, graphes, `scripts/` de ce dossier) peuvent importer plusieurs modules, comme `main.py`.
- Une bibliothèque ne contient que des fonctions : pas de bloc `if __name__ == "__main__":` de démonstration dans `diffusion_factors/calcul.py` (Garance l'a supprimé exprès).

## Paramètres

- **Aucun choix numérique ou physique dans les modules.** Tout ce qui est un choix (nombre de points, rayons, r_m, ordre de Lebedev, itérations de Becke, maille, température…) va dans `parameters/`, est lu par `main.py` (ou un script) et passé en argument.
- Ce qui reste dans les modules, ce sont les **formules** du papier (polynôme de Becke, quadrature de Tchebychev, transformation radiale…).
- Les réglages purement techniques (taille des paquets `chunk`) peuvent rester des valeurs par défaut.
- Pas de valeur par défaut pour un argument qui est un choix de méthode (exemple : `radii` et `n_iter` de `becke_weights` sont obligatoires, pour qu'un oubli ne donne pas en silence un autre résultat).
- Changer un paramètre de grille impose de regénérer les densités Multiwfn (voir known-issues.md).

## Façon de travailler avec l'équipe

- Le code est écrit à plusieurs (voir project.md, « Équipe »). Quand on parle d'un morceau écrit par un collègue, **expliquer d'abord ce qu'il fait, depuis le début**, sans supposer que l'interlocuteur le connaît.
- **Demander avant de modifier** le code, sauf demande explicite. Lire et analyser sans modifier est toujours possible.
- Avancer par petites étapes, d'abord simples (« naïves »), puis améliorer.
- Avant une refonte, enregistrer les résultats actuels (dans un dossier temporaire, hors du dépôt) et vérifier après coup qu'ils sont identiques. Toutes les refontes du 2026-12-13 ont été vérifiées ainsi (écarts de 0 à 1e-10).
- Si un fichier a changé depuis la dernière lecture, c'est en général l'utilisateur ou son éditeur : le relire, ne pas annuler le changement, le signaler s'il casse quelque chose. L'éditeur de Garance trie les imports automatiquement.
- Ne pas commiter ni pousser sans qu'on le demande.

## Git

- Dépôt : github.com/Gamal-on/Atomes.
- Une branche par fonctionnalité, puis une PR vers **`dev1`** (branche d'intégration). `main` est très en retard sur `dev1`.
- Les messages de commit de l'équipe sont courts, souvent préfixés « yip : ».

## Commandes

Toujours depuis la racine du dépôt.

| commande | effet |
|---|---|
| `uv sync` | crée l'environnement |
| `uv run python main.py` | pipeline complet |
| `uv run pytest` | tests (`tests/`, `diffusion_factors/test_poids.py`, `diffusion_factors/test_calcul.py`) |
| `python diffusion_factors/test_poids.py` | les 7 vérifications de poids, avec les valeurs affichées |
| `python diffusion_factors/test_calcul.py` | les 7 vérifications des facteurs de diffusion, avec les valeurs affichées |
| `python diffusion_factors/graphe_poids.py [image.png]` | 6 graphes des poids d'intégration |
| `python -m becke_grid.becke_grid` | graphe de la grille de H2O |
| `python -m docs.agents.scripts.check_multiwfn_grid` | les densités Multiwfn correspondent-elles à la grille ? |
| `python -m docs.agents.scripts.check_integration` | intégration et f_j sur des densités analytiques |
| `just lint`, `just ty`, `just precommit` | ruff, vérification de types |

## Dépendances

- **pyscf a été retiré du projet** le 2026-12-13 : il était importé mais n'était ni dans `pyproject.toml` ni installé. Les rayons de Bragg-Slater sont dans `parameters/grid.py`. Ne pas le réintroduire.
- Dépendances réelles : numpy, matplotlib, plotly, pandas (voir `pyproject.toml`).
