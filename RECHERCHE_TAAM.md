# Bases de données TAAM (*Transferable Aspherical Atom Model*)

> **En bref :** Le **TAAM** remplace les facteurs de diffusion sphériques de l'IAM par des **pseudo-atomes multipolaires** (formalisme de Hansen–Coppens) pré-calculés et transférables depuis une banque de types d'atomes chimiques. C'est l'alternative rapide au **HAR** (qui recalcule une fonction d'onde quantique *ab initio* pour chaque cristal).

---

## 1. Positionnement : IAM vs TAAM vs HAR

| Modèle | Description de $\rho_j(\mathbf{r})$ | Calcul quantique par structure ? | Précision sur l'urée | Coût de calcul |
| :--- | :--- | :--- | :--- | :--- |
| **IAM** | Densité atomique sphérique isolée (Thakkar / Cromer–Mann) | Non | Faible (liaisons $\text{C=O}$, $\text{C–N}$, $\text{N–H}$ et doublets libres absents) | Instantané |
| **TAAM** | Banque de paramètres multipolaires Hansen–Coppens ($P_{\text{val}}, \kappa, P_{lm}, \kappa'$) par environnement chimique | Non (banque pré-calculée) | Très proche du HAR pour liaisons covalentes et longueurs $\text{N–H}$ | Quasi instantané (ms–s) |
| **HAR** | Partitionnement de Hirshfeld d'une fonction d'onde QM (ORCA + NoSpherA2 / Tonto) | Oui (DFT / HF, éventuellement avec champ cristallin) | Référence (capture la polarisation spécifique du cristal) | Seconds à minutes |

---

## 2. Principales bases de données TAAM disponibles

### 2.1 **MATTS** (*Multipolar Atom Types from Theory and Statistics* — ex-**UBDB**)
- **Origine :** Groupe de P. M. Dominiak (Université de Varsovie, suite de *University at Buffalo Databank*, UBDB2018 → MATTS2021).
- **Méthode de construction :** Densités théoriques calculées en **B3LYP / 6-31G\*\*** (puis moyennées sur de nombreuses molécules organiques et biologiques), paramétrées dans le formalisme de Hansen–Coppens.
- **Couverture :** Très complète pour la chimie organique (`C`, `N`, `O`, `H`, `S`, `P`, halogènes) — couvre nativement tous les types d'atomes de l'urée (`C` carbonyle $sp^2$ lié à `O` + 2 `N`, `O` carbonyle, `N` amide planaire, `H` liés à `N`).
- **Accès & logiciels :**
  - Distribuée gratuitement (usage académique) avec **DiSCaMB** (`discambMATTS2tsc`) qui exporte directement des tables **`.tsc`** compatibles avec **Olex2** et notre parseur [`Benchmark_ORCA/tsc_tools.py`](Benchmark_ORCA/tsc_tools.py) !
  - Site / dépôt : `http://4xeden.uw.edu.pl/software/discamb/` et `https://github.com/discamb-project/DiSCaMB`.

### 2.2 **ELMAM2** (*Experimental Library of Multipolar Atom Models*)
- **Origine :** Groupe de C. Lecomte & C. Jelsch (Université de Lorraine, Nancy — équipe CRM2).
- **Méthode de construction :** Paramètres multipolaires extraits de **données expérimentales** de diffraction X haute résolution (peptides, acides aminés, petites molécules organiques).
- **Spécificité :** Capture *implicitement* une partie de la polarisation moyenne des liaisons hydrogène en phase solide (puisque calibrée sur des cristaux expérimentaux), au contraire des banques purement phase gaz.
- **Accès & logiciels :** Intégrée dans **MoPro** / **MoProViewer** (`http://crm2.univ-lorraine.fr/lab/fr/software/mopro/`).

### 2.3 **Invariom** (GID — *Generalized Invariom Database*)
- **Origine :** Groupe de B. Dittrich.
- **Méthode de construction :** Calculs théoriques en **B3LYP / D95++(3df,3pd)** sur des molécules modèles représentatives de chaque environnement de plus proches voisins (*nearest-neighbour environment*).
- **Accès & logiciels :** Utilisable avec **InvariomTool** / **XD2016** / **MoPro**.

---

## 3. Intérêt concret pour le projet `Atome` (urée)

1. **Test de référence supplémentaire au format `.tsc` :**
   Avec **`DiSCaMB` + `MATTS`**, on peut générer un fichier `urea_taam.tsc` en une commande et le charger directement avec [`Benchmark_ORCA/tsc_tools.py`](Benchmark_ORCA/tsc_tools.py) pour comparer côte à côte :
   - **IAM** (`NoSpherA2 -IAM`)
   - **TAAM** (`DiSCaMB` / `MATTS`)
   - **HAR molécule isolée** (`Benchmark_ORCA/nosphera2/urea_ref.tsc` et notre pipeline `Diffusion/scattering_factors.py`)
   - **CRYSTAL14 périodique** (`Data_FS/FS Théorique + Phase.out`)
2. **Interprétation physique des densités résiduelles $\Delta\rho$ :**
   La différence **TAAM vs HAR (molécule isolée)** et **HAR (molécule isolée) vs CRYSTAL14** permet de séparer proprement :
   - la densité de déformation covalente (déjà présente dans TAAM et HAR isolé),
   - la polarisation intermoléculaire due aux liaisons hydrogène $\text{N–H}\cdots\text{O}$ du cristal d'urée (absente en molécule isolée, visible dans CRYSTAL14 et dans les données synchrotron de Birkedal *et al.*).
