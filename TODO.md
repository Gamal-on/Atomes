# Choses à faire — Projet Atome

> Retranscription du tableau d'avancement et répartition des tâches de l'équipe.
> Sur la branche **`damien-IA`**, les tâches ci-dessous ont été avancées/complétées et validées par la suite de tests `tests/` (`21/21 OK`), incluant le pipeline complet dans `main.py` et le benchmark ORCA+NoSpherA2 en géométrie gaz et cristal.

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

## 2. État d'avancement par étape (sur `damien-IA`)

| Étape | Développement / Statut | Tests | Responsable(s) |
| :--- | :--- | :--- | :--- |
| **① Grille** | **Corrigé & vérifié** *(bug degrés → radians Lebedev corrigé dans `Grid/becke_grid.py`, imports corrigés dans `Grid/calcul.py`)* | `tests/test_grid.py` (**OK**) | Garance (code), Garance & Yann (tests) |
| **② HAR** | **OK** | `tests/test_hirshfeld.py` + benchmark **ORCA 6.1.1 + NoSpherA2** (`Benchmark_ORCA/nosphera2/urea_ref.tsc`, $R(f_j) = 0{,}29\,\%$) + notice `Benchmark_ORCA/README.md` (**OK**) | Damien (comparaison & notice) |
| **③ Diffusion** | **Implémenté** (`Diffusion/scattering_factors.py`, 32,0000 $e^-$ conservés, renseigne `dict_atom["f_j"]`) | `tests/test_diffusion.py` (**OK**) | Yann |
| **④ DW** | **Implémenté** (`Structure_Factors/structure_factors.py` : parseur ADP CRYSTAL14 + Birkedal 123 K symétrisés $P\bar{4}2_1m$ + Gram-Charlier optionnel) ; reste à intégrer la nouvelle version CRYSTAL si besoin | `tests/test_structure_factors.py` (**OK**) | Mathilde & Garance (code), Mathilde (tests) |
| **⑤ Structure** | **OK** *(pont `dict_atom["f_j"]` → $F(h,k,l)$ résolu dans `Structure_Factors/structure_factors.py`)* | `tests/test_structure_factors.py` (**OK**) | — |
| **⑥ Carte** | **OK** *(module réutilisable `Residual_Densities/fourier_map.py`)* | `tests/test_residual_densities.py` (**OK**) | — |

---

## 3. Tâches à faire par personne

### Damien
- [x] **HAR / ORCA + NoSpherA2** : Générer la table `.tsc` de référence, comparer notre HAR (`R = 0.29 %`) et rédiger la notice ([`Benchmark_ORCA/README.md`](Benchmark_ORCA/README.md)).
- [x] **Orca / Tonto** : Documenter le choix ORCA + NoSpherA2 vs Tonto ([`JUSTIFICATION_BENCHMARK_HAR.md`](JUSTIFICATION_BENCHMARK_HAR.md)).
- [x] **Cas anharmonique (Gram-Charlier)** : Se renseigner et documenter l'intégration ([`INTEGRATION_ANHARMONICITE.md`](INTEGRATION_ANHARMONICITE.md), implémenté dans `debye_waller_gram_charlier`).
- [x] **Base de données TAAM** : Recherche effectuée et documentée ([`RECHERCHE_TAAM.md`](RECHERCHE_TAAM.md) : MATTS/UBDB, ELMAM2, Invariom).

### Garance
- [x] **① Grille** : Vérification effectuée et bug critique degrés $\to$ radians corrigé (`Grid/becke_grid.py`).
- [x] **① Grille (tests)** : Tests ajoutés dans `tests/test_grid.py`.
- [ ] **④ DW** : Vérifier/intégrer la nouvelle version de Crystal *(avec Mathilde)*.
- [ ] **Formation** : Se former à **Crystal** *(avec Mathilde)*.

### Yann
- [x] **① Grille (tests)** : Tests ajoutés dans `tests/test_grid.py`.
- [x] **③ Diffusion** : Module `Diffusion/scattering_factors.py` implémenté (`dict_atom["f_j"]`).
- [x] **③ Diffusion (tests)** : Tests ajoutés et validés contre NoSpherA2 (`tests/test_diffusion.py`).

### Mathilde
- [ ] **④ DW** : Vérifier/intégrer la nouvelle version de Crystal *(avec Garance)*.
- [x] **④ DW (tests)** : Tests ajoutés dans `tests/test_structure_factors.py`.
- [ ] **Formation** : Se former à **Crystal** *(avec Garance)*.
- [x] **Validation de la chaîne ① → ③** *(à $T = 0\text{ K}$ face à CRYSTAL14)* : Validé dans `tests/test_structure_factors.py` ($F(0,0,0) = 64$, $R_1 = 1{,}50\,\%$ et $R_{\text{complexe}} = 1{,}50\,\%$ avec les positions cristallines CRYSTAL14).

### Non assigné (à répartir)
- [x] **⑤ Structure (tests)** : Tests écrits et validés dans `tests/test_structure_factors.py`.
- [x] **⑥ Carte (tests)** : Tests écrits et validés dans `tests/test_residual_densities.py`.
- [x] **Intégration `main.py`** : Pipeline complet ① → ⑥ branché dans `main.py` (génère `Residual_Densities/delta_rho_pipeline.npz` compatible `Plot 3D.py`, validé par `tests/test_pipeline_e2e.py`).
- [ ] **Revue & fusion d'équipe** : Aligner `damien-IA` avec les branches des coéquipiers (`Mathilde`, `modif_grille`, `integration`) et décider de la stratégie finale pour **④ DW** (ADP Birkedal 123 K vs CRYSTAL14 148 K vs anharmonicité Gram-Charlier).
