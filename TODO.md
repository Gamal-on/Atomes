# Choses à faire — Projet Atome

> Retranscription du tableau d'avancement et répartition des tâches de l'équipe.

---

## 1. Pipeline global & données associées

```text
Extra ──▶ ① Grille ──▶ ② HAR ──▶ ③ Diffusion ──▶ ④ DW ──▶ ⑤ Structure ──▶ ⑥ Carte
```

| Étape | Sortie / variable clé |
| :--- | :--- |
| **Extra** | `dict_atom` |
| **① Grille** | `grid` |
| **② HAR** | `dict_atom["Hirshfeld"]` |
| **③ Diffusion** | `dict_atom["f_j"]` |
| **④ DW** | Facteur de Debye-Waller |
| **⑤ Structure** | Facteurs de structure |
| **⑥ Carte** | Carte de densité résiduelle |

---

## 2. État d'avancement par étape

| Étape | Développement / Statut | Tests | Responsable(s) |
| :--- | :--- | :--- | :--- |
| **① Grille** | À vérifier | Mettre les tests dans le dossier `test` | Garance (code), Garance & Yann (tests) |
| **② HAR** | **OK** | Tests faits (**OK**) + comparer notre HAR avec ceux de Tonto (faire une notice) | Damien (comparaison Tonto & notice) |
| **③ Diffusion** | À terminer | Refaire des nouveaux tests et vérifier que ça marche | Yann |
| **④ DW** | - Coller l'ancienne version<br>- Crystal nouvelle version | Faire des tests | Mathilde & Garance (code), Mathilde (tests) |
| **⑤ Structure** | **OK**<br>*(Point à voir : comment récupérer les données de diffusion ?)* | Faire des tests *(à faire)* | — |
| **⑥ Carte** | **OK** | Faire des tests *(à faire)* | — |

---

## 3. Tâches à faire par personne

### Damien
- [ ] **HAR / Tonto** : Comparer notre HAR avec ceux de Tonto et rédiger une **notice**.
- [ ] **Orca / Tonto** : Lire/faire la documentation pour savoir lequel utiliser *(en lien avec la comparaison HAR / Tonto)*.
- [ ] **Cas anharmonique (Gram-Charlier)** : Se renseigner.
- [ ] **Base de données TAAM ?** : À chercher.

### Garance
- [ ] **① Grille** : Vérifier le module Grille.
- [ ] **① Grille (tests)** : Mettre les tests dans le dossier `test` *(avec Yann)*.
- [ ] **④ DW** : Coller l'ancienne version & intégrer la nouvelle version de Crystal *(avec Mathilde)*.
- [ ] **Formation** : Se former à **Crystal** *(avec Mathilde)*.

### Yann
- [ ] **① Grille (tests)** : Mettre les tests dans le dossier `test` *(avec Garance)*.
- [ ] **③ Diffusion** : Terminer le module Diffusion.
- [ ] **③ Diffusion (tests)** : Refaire des nouveaux tests et s'assurer que tout fonctionne.

### Mathilde
- [ ] **④ DW** : Coller l'ancienne version & intégrer la nouvelle version de Crystal *(avec Garance)*.
- [ ] **④ DW (tests)** : Faire des tests pour le module DW.
- [ ] **Formation** : Se former à **Crystal** *(avec Garance)*.
- [ ] **Validation de la chaîne ① → ③** *(à partir de `dict_atom["f_j"]`)* :
  - [ ] Calculer les facteurs de structure ($F_{\text{structure}}$) à $T = 0\text{ K}$.
  - [ ] Les comparer à ceux de **Crystal**.

### Non assigné (à répartir)
- [ ] **⑤ Structure (tests)** : Écrire et ajouter des tests pour le module Structure.
- [ ] **⑥ Carte (tests)** : Écrire et ajouter des tests pour le module Carte (densités résiduelles).

---

## 4. Points ouverts / rappels
- **⑤ Structure** : Clarifier comment récupérer les données de diffusion en entrée.
