# Plan d'implémentation — Benchmark ORCA + NoSpherA2 (tâche dédiée)

> **Rôle de ce document :** Fournir à un agent (ou développeur) tout le contexte du dépôt `Atome` et un plan d'exécution complet pour mettre en place **uniquement** la partie **ORCA + NoSpherA2** du benchmark décrit dans [`JUSTIFICATION_BENCHMARK_HAR.md`](JUSTIFICATION_BENCHMARK_HAR.md).
>
> **Périmètre strict :** D'autres personnes s'occupent du pipeline Python interne (`Grid/`, `Partitioning/`, `Structure_Factors/`, `Residual_Densities/`). **Ne pas modifier ces dossiers** sauf demande explicite : l'objectif ici est de produire la référence **ORCA + NoSpherA2** (`.gbw`/`.wfx` $\to$ `.tsc`) ainsi qu'un parseur/interface Python propre et testé pour que l'équipe puisse comparer ses $f_j(\vec{Q})$ à cette référence.

---

## 1. Contexte du dépôt `Atome`

### 1.1 Objectif scientifique global
Le projet reconstruit les facteurs de structure de l'urée cristalline ($\text{CO(NH}_2)_2$, groupe d'espace $P\bar{4}2_1m$, n° 113) à partir du partitionnement de Hirshfeld d'une densité quantique moléculaire (ChemCompute + Multiwfn), puis calcule des cartes de densité résiduelle face aux données expérimentales synchrotron de Birkedal *et al.* (2004).

Pour valider la chaîne numérique interne (sans mélanger les erreurs de quadrature avec des effets de polarisation cristalline), le choix méthodologique documenté dans [`JUSTIFICATION_BENCHMARK_HAR.md`](JUSTIFICATION_BENCHMARK_HAR.md) est de comparer les facteurs de diffusion atomiques asphériques $f_j(\vec{Q})$ au couple **ORCA + NoSpherA2** en **molécule isolée** (*ceteris paribus*).

### 1.2 Fichiers de référence déjà présents dans le dépôt
- [`JUSTIFICATION_BENCHMARK_HAR.md`](JUSTIFICATION_BENCHMARK_HAR.md) : justification scientifique et tableau comparatif des paramètres à verrouiller.
- [`Multiwfn_Data/urea.txt`](Multiwfn_Data/urea.txt) : fichier `.wfn` généré via Multiwfn à partir du calcul **ChemCompute** de référence :
  - **Méthode observée dans le fichier :** Hartree–Fock restreint (**RHF**), `THE HF ENERGY = -225.336415166488` Ha, `16 MOL ORBITALS`, `160 PRIMITIVES`, `8 NUCLEI`.
  - **Base :** `6-311G(d,p)` (32 primitives cartésiennes par atome lourd C/N/O avec `6d`, 8 primitives par H $\Rightarrow 4\times 32 + 4\times 8 = 160$ primitives).
  - **Coordonnées nucléaires exactes (en Bohr dans `urea.txt`, molécule dans le plan $yOz$)** :
    | Atome | $x$ (Bohr) | $y$ (Bohr) | $z$ (Bohr) | $x$ (Å) | $y$ (Å) | $z$ (Å) |
    |---|---:|---:|---:|---:|---:|---:|
    | `C1` | `0.00000000` | `0.00000000` | `0.27127625` | `0.000000` | `0.000000` | `0.143553` |
    | `O2` | `0.00000000` | `0.00000000` | `2.57183145` | `0.000000` | `0.000000` | `1.360955` |
    | `N3` | `-0.00000000` | `2.19124748` | `-1.13016901` | `-0.000000` | `1.159558` | `-0.598060` |
    | `H4` | `-0.00000000` | `3.82399079` | `-0.16283653` | `-0.000000` | `2.023569` | `-0.086169` |
    | `H5` | `-0.00000000` | `2.24084147` | `-3.02713496` | `-0.000000` | `1.185802` | `-1.601891` |
    | `N6` | `0.00000000` | `-2.19124748` | `-1.13016901` | `0.000000` | `-1.159558` | `-0.598060` |
    | `H7` | `0.00000000` | `-2.24084147` | `-3.02713496` | `0.000000` | `-1.185802` | `-1.601891` |
    | `H8` | `0.00000000` | `-3.82399079` | `-0.16283653` | `0.000000` | `-2.023569` | `-0.086169` |
    *(Longueurs de liaison en phase gaz : $\text{C=O} = 1{,}2174\text{ \AA}$, $\text{C–N} = 1{,}3764\text{ \AA}$, $\text{N–H} \approx 1{,}0042\text{ \AA}$.)*
- [`Data_FS/urea_pack.cif`](Data_FS/urea_pack.cif) : fichier CIF cristallographique (maille $P\bar{4}2_1m$, $a = b = 5{,}661\text{ \AA}$, $c = 4{,}712\text{ \AA}$, $\alpha = \beta = \gamma = 90^\circ$).
- [`Data_FS/FS expérimentaux.hkl`](Data_FS/FS%20exp%C3%A9rimentaux.hkl) : `1045` réflexions mesurées ($h \in [-15, 15],\, k \in [-15, 0],\, l \in [-13, 0]$).
- [`Data_FS/FS Théorique + Phase.out`](Data_FS/FS%20Th%C3%A9orique%20%2B%20Phase.out) : sortie CRYSTAL14 ($a = b = 5{,}578\text{ \AA}$, $c = 4{,}686\text{ \AA}$ à 148 K ; géométrie cristal : $\text{C=O} = 1{,}256\text{ \AA}$, $\text{C–N} = 1{,}340\text{ \AA}$).
- [`pyproject.toml`](pyproject.toml) & [`ruff.toml`](ruff.toml) : Python `>= 3.12`, dépendances (`numpy`, `pandas`, `matplotlib`, `plotly`), outils dev (`ruff`, `ty`, `pytest`, `uv`).

### 1.3 Point d'attention critique sur les géométries (`urea.txt` vs `urea_pack.cif`)
Il existe une **différence de géométrie** entre :
- `Multiwfn_Data/urea.txt` (optimisée en phase gaz sous ChemCompute : $\text{C=O} = 1{,}2174\text{ \AA}$),
- `Data_FS/urea_pack.cif` / CRYSTAL14 (géométrie expérimentale cristalline : $\text{C=O} = 1{,}256\text{ \AA}$).

Dans **NoSpherA2**, les coordonnées du fichier `.wfx`/`.gbw` doivent correspondre à celles du `.cif` utilisé pour calculer la table `.tsc`. Il faut donc traiter explicitement cet alignement dès la Phase 2 (voir ci-dessous).

---

## 2. Plan d'implémentation détaillé

### Phase 1 — Diagnostic de l'environnement (outils externes & Python)
1. **Vérifier les binaires disponibles sur la machine :**
   - Chercher `orca` / `orca_2aim` dans le `PATH` ou les dossiers d'installation usuels.
   - Chercher `NoSpherA2` (binaire autonome `NoSpherA2.exe` / `NoSpherA2` ou installation via **Olex2**).
   - Vérifier si `uv` / `.venv` / `pytest` / `ruff` / `ty` sont disponibles pour la partie Python.
2. **Stratégie selon le résultat :**
   - **Si ORCA et NoSpherA2 sont installés localement :** exécuter les calculs directement et produire les vrais fichiers `.gbw`, `.wfx` et `.tsc`.
   - **Si ORCA ou NoSpherA2 ne sont pas installés / accessibles dans le sandbox :** générer **tous** les fichiers d'entrée exacts (`.inp`, `.cif` adapté, scripts de lancement PowerShell/Bash + commande NoSpherA2 exacte), plus un jeu de test `.tsc` synthétique minimal pour valider le parseur Python en `pytest` ; puis documenter la commande exacte à exécuter par l'utilisateur.

---

### Phase 2 — Préparation de l'entrée ORCA (`Benchmark_ORCA/orca/`)
1. **Créer un fichier d'entrée ORCA strictement *ceteris paribus* avec `Multiwfn_Data/urea.txt` :**
   - Utiliser **exactement** les 8 coordonnées en **Bohr** extraites de `Multiwfn_Data/urea.txt` (sans ré-optimisation géométrique : calcul single-point).
   - Méthode et base :
     - **`! RHF 6-311G(d,p) TightSCF Aim`** (pour reproduire le calcul RHF de `urea.txt`, en vérifiant si ORCA doit utiliser `6d` cartésiens pour égaler exactement `THE HF ENERGY = -225.336415166488 Ha` et les `160` primitives ; prévoir également une variante commentée `! B3LYP 6-311G(d,p)` au cas où l'équipe basculerait vers DFT).
   - Le mot-clé `Aim` (ou l'utilitaire `orca_2aim`) produit le fichier **`.wfx`** en plus du **`.gbw`**.
2. **Critère de validation de la phase ORCA :**
   - Vérifier que l'énergie SCF d'ORCA concorde avec `-225.336415166488 Ha` (vérifier l'écart entre `5d` sphérique et `6d` cartésien : en Pople `6-311G(d,p)`, la variante `6d` de ChemCompute/Gaussian donne 160 primitives, alors que le défaut d'ORCA est `5d`).
   - Vérifier la présence et l'intégrité du `.gbw` et du `.wfx` (8 noyaux, charge 0, multiplicité 1, 32 électrons).

---

### Phase 3 — Préparation du `.cif` et exécution de NoSpherA2 (`Benchmark_ORCA/nosphera2/`)
1. **Construire un `.cif` cohérent avec la géométrie de `urea.txt` :**
   - Ne **pas** injecter un `.wfx` phase gaz (`C=O = 1.2174 Å`) directement avec `urea_pack.cif` (`C=O = 1.256 Å`) sans alignement : NoSpherA2 projette les positions atomiques du `.cif` sur celles du `.wfx`.
   - **Solution propre :** écrire un script Python utilitaire (`Benchmark_ORCA/prepare_cif.py`) qui :
     1. Lit les coordonnées exactes de `Multiwfn_Data/urea.txt` (molécule dans le plan $yOz$).
     2. Calcule la transformation rigide (rotation + translation) qui aligne le centre `C` et l'axe `C=O` + plan moléculaire sur la molécule A de référence du cristal ($P\bar{4}2_1m$, $a = b = 5{,}578\text{ \AA}, c = 4{,}686\text{ \AA}$ ou $5{,}661\text{ \AA} / 4{,}712\text{ \AA}$ — paramètre configurable, en gardant la trace de la matrice de rotation $R_{\text{mol}\to\text{cristal}}$ pour les coéquipiers !).
     3. Génère un fichier `urea_gas_in_cell.cif` propre (avec la symétrie $P\bar{4}2_1m$ ou une maille $P1$ selon le besoin de validation) dans lequel **la géométrie interne de la molécule est identique à celle de `urea.txt`**.
     4. *Option secondaire :* prévoir aussi un script/mode pour le cas où l'équipe déciderait ultérieurement de ré-évaluer `urea.txt` à la géométrie cristalline exacte de `urea_pack.cif`.
2. **Configurer et lancer NoSpherA2 en mode « molécule isolée » :**
   - **Paramètres obligatoires pour respecter `JUSTIFICATION_BENCHMARK_HAR.md` :**
     - Source de fonction d'onde : fichier `.gbw` ou `.wfx` généré à la Phase 2.
     - **Champ cristallin / charges ponctuelles (`SC-ECP`, `cluster charges`, `QMMM`) : DÉSACTIVÉ** (molécule isolée dans le vide, pour ne pas introduire de polarisation cristalline absente de ChemCompute/Multiwfn).
     - **Densités promoléculaires :** table sphérique standard pré-tabulée de NoSpherA2 (Thakkar).
     - **Grille d'intégration de référence :** grille fine Becke/Lebedev (ex. précision `High` ou `Normal` / `Max` documentée dans le fichier de log).
     - **Réflexions cibles :** `Data_FS/FS expérimentaux.hkl` (et ajouter `(0, 0, 0)` ou vérifier si NoSpherA2 accepte/exporte `hkl` étendu pour le contrôle de charge totale $\sum_j f_j(\vec{0}) = 32\ e^-$).
   - Produire la table de facteurs de diffusion asphériques : **`Benchmark_ORCA/nosphera2/urea_ref.tsc`**.

---

### Phase 4 — Parseur `.tsc` et interface Python pour l'équipe (`Benchmark_ORCA/tsc_tools.py`)
Puisque d'autres personnes implémentent le calcul Python de $f_j(\vec{Q})$, fournir un module Python autonome, propre, typé et testé qui expose exactement les données de référence ORCA + NoSpherA2 :

1. **Parseur de fichier `.tsc`** (`load_tsc(filepath: Path | str)`) :
   - Lire l'en-tête clé-valeur (`TITLE:`, `SYMM:`, `SCATTERING_FACTORS:`, etc.) jusqu'au marqueur `DATA:`.
   - Gérer les deux modes `SYMM:` :
     - `SYMM: expanded`
     - Liste de matrices de symétrie explicites (`1 0 0 0 1 0 ... ; ...`).
   - Parser chaque ligne de données `h k l val_1 val_2 ... val_N`, où chaque `val_j` est au format `re,im` (ou flottant réel selon la version), en gérant proprement les indices négatifs collés éventuels.
   - Retourner une structure claire (`dataclass` ou `dict`), par ex. :
     ```python
     {
         "header": {"SYMM": ..., "SCATTERING_FACTORS": [...]},
         "atom_labels": [...],
         "factors": {(h, k, l): {label: complex(re, im), ...}},
     }
     ```
2. **Contrôles de cohérence automatisés** (`validate_tsc(tsc_data)`) :
   - Aucune valeur `NaN` ou `Inf`.
   - Nombre de colonnes cohérent avec `SCATTERING_FACTORS` (par ex. 5 atomes uniques dans l'unité asymétrique de $P\bar{4}2_1m$ : `C1, O1, N1, H1, H2`, ou 8 atomes en $P1$).
   - Vérification de décroissance physique de $|f_j(\vec{Q})|$ avec $\sin\theta/\lambda$ et vérification des valeurs à bas angle ($f_{\text{O}} \to 8$, $f_{\text{N}} \to 7$, $f_{\text{C}} \to 6$, $f_{\text{H}} \to 1$ quand $|\vec{Q}| \to 0$).
3. **Helper de comparaison prêt à brancher** (`compare_with_tsc(fj_computed, tsc_data, label_map=None)`) :
   - Prend en entrée un dictionnaire `{(h, k, l): {atom_label: complex}}` fourni par les coéquipiers.
   - Calcule par atome et globalement :
     - erreur absolue max $|\Delta f_j|$,
     - erreur RMS,
     - facteur d'accord $R(f_j) = \frac{\sum |f_j^{\text{calc}} - f_j^{\text{ref}}|}{\sum |f_j^{\text{ref}}|}$,
     - profil d'erreur par tranche de $\sin\theta/\lambda$.
   - *Note :* Documenter clairement la correspondance des labels et du repère de phase ($e^{+i\vec{Q}\cdot(\vec{r}-\vec{r}_j)}$ vs $e^{-i\vec{Q}\cdot(\vec{r}-\vec{r}_j)}$, et transformation éventuelle des parties imaginaires si le `.tsc` est dans le repère du `.cif` et les $f_j$ des coéquipiers dans le repère de `urea.txt`).
4. **Tests unitaires (`Benchmark_ORCA/tests/test_tsc_tools.py`)** :
   - Tester `load_tsc` sur un extrait `.tsc` synthétique (couvrant `SYMM: expanded`, matrices de symétrie, parties complexes `re,im`, commentaires/en-têtes).
   - Tester `compare_with_tsc` (erreur nulle sur données identiques, détection d'erreur de phase/échelle).
   - Respecter `ruff.toml` (`line-length = 88`, `PTH`, `I`, `UP`, etc.).

---

### Phase 5 — Livrables et documentation de sortie (`Benchmark_ORCA/README.md`)
Créer un dossier dédié **`Benchmark_ORCA/`** contenant :
- `Benchmark_ORCA/README.md` :
  - Version exacte d'ORCA et de NoSpherA2 utilisée, commande exacte lancée, énergie HF/DFT obtenue, temps de calcul.
  - Table de correspondance exacte entre les atomes de `Multiwfn_Data/urea.txt` (`C1, O2, N3, H4, H5, N6, H7, H8`), le `.cif` et les colonnes du `.tsc`.
  - Matrice de rotation $R_{\text{mol}\to\text{cristal}}$ et convention de signe de la transformée de Fourier utilisée par NoSpherA2 pour les facteurs $f_j(\vec{Q})$.
  - Exemple minimal en 5 lignes montrant aux coéquipiers comment appeler `load_tsc` et `compare_with_tsc`.
- `Benchmark_ORCA/orca/` : `urea_rhf.inp` (et log / `.wfx` si taille raisonnable).
- `Benchmark_ORCA/nosphera2/` : `urea_gas_in_cell.cif`, commande/config NoSpherA2, et `urea_ref.tsc`.
- `Benchmark_ORCA/prepare_cif.py`, `Benchmark_ORCA/tsc_tools.py`, `Benchmark_ORCA/tests/test_tsc_tools.py`.

---

## 3. Pièges critiques à éviter (Checklist pour l'agent)

1. **Ne pas modifier les autres dossiers du projet** (`Grid/`, `Partitioning/`, `Structure_Factors/`, `Residual_Densities/`, `Extract_Parameters/`), qui sont gérés par d'autres membres.
2. **Ne pas activer de champ cristallin (charges ponctuelles / SC-ECP) dans NoSpherA2** : cela briserait la comparaison *ceteris paribus* avec `Multiwfn_Data/urea.txt` (molécule isolée).
3. **Vérifier `5d` vs `6d` dans ORCA** : `Multiwfn_Data/urea.txt` a 160 primitives cartésiennes (`6d`) ; comparer l'énergie HF d'ORCA à `-225.336415166488 Ha` et documenter tout écart éventuel (`5d` vs `6d` ou intégration DFT si applicable).
4. **Ne pas mélanger géométrie gaz et géométrie cristal entre `.wfx` et `.cif`** : s'assurer que les positions atomiques dans le `.cif` envoyé à NoSpherA2 ont exactement les longueurs/angles de `Multiwfn_Data/urea.txt`.
5. **Vérifier les conventions de repère et de symétrie dans le `.tsc`** : documenter si `NoSpherA2` sort l'unité asymétrique (5 atomes) ou la molécule entière (8 atomes), et la convention de phase $f_j(\mathbf{h}) = \int \rho_j(\mathbf{r}) e^{\pm 2\pi i \mathbf{h}\cdot(\mathbf{r}-\mathbf{r}_j)} d\mathbf{r}$ pour éviter toute inversion complexe lors de la comparaison avec les coéquipiers.
