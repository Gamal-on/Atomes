# Justification méthodologique du benchmark HAR : ORCA + NoSpherA2 vs Tonto

> **En bref :** Pour valider numériquement notre reconstruction des facteurs de diffusion asphériques $f_j(\vec{Q})$ de l'urée, nous retenons le couple **ORCA + NoSpherA2** (en mode molécule isolée) plutôt que **Tonto**. Ce choix garantit un test *ceteris paribus* exact avec notre chaîne **ChemCompute + Multiwfn** et fournit directement une table de référence `.tsc` comparable réflexion par réflexion.

---

## 1. Clarification d'architecture : ORCA, NoSpherA2 et Tonto

Avant de comparer les approches, il est utile de distinguer le rôle exact de chaque logiciel (on ne couple pas « ORCA + Tonto ») :

- **ORCA** : logiciel moderne de chimie quantique. Il résout uniquement la partie électronique (Hartree–Fock ou DFT) et exporte la fonction d'onde moléculaire (`.gbw` / `.wfx`).
- **NoSpherA2** : moteur de cristallographie quantique (intégré à Olex2 ou utilisable en ligne de commande). Il lit une fonction d'onde issue d'un moteur quantique (ORCA, PySCF, Gaussian, Tonto…), effectue le **partitionnement de Hirshfeld** à l'aide des densités atomiques sphériques tabulées de **Thakkar** sur des grilles de **Becke**, et exporte les facteurs de diffusion asphériques $f_j(h, k, l)$ dans un fichier texte **`.tsc`**.
- **Tonto** : logiciel historique tout-en-un du *Hirshfeld Atom Refinement* (HAR), qui couple calcul quantique, environnement cristallin, partitionnement et raffinement dans un même outil, mais moins modulaire et moins activement maintenu qu'ORCA + NoSpherA2.

On compare donc **ORCA + NoSpherA2** à **Tonto** (l'approche HAR historique).

---

## 2. Cohérence physique : l'approximation de la « molécule isolée »

- **Notre pipeline actuel (`Atome`) :** La fonction d'onde moléculaire de l'urée ([`Multiwfn_Data/urea.txt`](Multiwfn_Data/urea.txt)) est calculée sous **ChemCompute** en phase gaz (molécule isolée dans le vide, RHF / `6-311G(d,p)`). Les densités atomiques sphériques isolées $\rho_j^{\text{pro}}(\vec{r})$ et la densité promoléculaire $\rho^{\text{M}}(\vec{r}) = \sum_B \rho_B^{\text{pro}}(\vec{r})$ sont ensuite évaluées sur notre maillage via **Multiwfn**.
- **Alignement avec ORCA + NoSpherA2 :** Par défaut en calcul single-point, **ORCA** traite une **molécule isolée dans le vide** et supporte nativement la base `6-311G(d,p)`. En transmettant sa fonction d'onde (`.gbw` / `.wfx`) à **NoSpherA2** *sans* charges de cluster cristallin, le partitionnement de Hirshfeld utilise les densités sphériques pré-tabulées de Thakkar — une démarche directement analogue à notre protocole ChemCompute + Multiwfn.
- **Pourquoi éviter le protocole HAR standard de Tonto pour ce test :** Dans les raffinements HAR classiques avec Tonto, on active généralement un **champ cristallin électrostatique auto-cohérent** (amas de charges ponctuelles et dipôles représentant les mailles voisines). Dans le cristal d'urée, fortement structuré par des liaisons hydrogène $\text{N}-\text{H}\cdots\text{O}$, cet environnement polarise sensiblement la densité électronique. Comparer notre modèle en phase gaz à une densité polarisée par le cristal mélangerait deux sources d'écart impossibles à séparer :
  1. Les erreurs numériques de notre quadrature (**Gauss–Chebyshev × Lebedev**).
  2. Les effets physiques de polarisation cristalline, absents de notre modèle ChemCompute.

---

## 3. Isolation stricte des erreurs numériques (Test *ceteris paribus*)

Pour valider notre moteur d'intégration ([`Grid/becke_grid.py`](Grid/becke_grid.py) et [`Grid/calcul.py`](Grid/calcul.py)), toutes les hypothèses quantiques et géométriques doivent être figées à l'identique :

| Paramètre | Notre pipeline Python | Benchmark ORCA + NoSpherA2 | Approche historique Tonto (HAR) |
| :--- | :--- | :--- | :--- |
| **Rôle logiciel** | Quadrature + TF sur `.wfn` ChemCompute | ORCA (QM) + NoSpherA2 (Hirshfeld $\to$ `.tsc`) | Moteur tout-en-un couplé au raffinement |
| **Système simulé** | Molécule d'urée isolée (vide) | Molécule d'urée isolée (charges de cluster désactivées) | Molécule typiquement polarisée par un amas de charges |
| **Géométrie nucléaire** | Optimisée ChemCompute (`urea.txt`) | Identique (importée sans ré-optimisation) | Issue du `.cif` / ré-optimisée au cours du HAR |
| **Méthode & base** | RHF (ou DFT) / `6-311G(d,p)` | RHF (ou DFT) / `6-311G(d,p)` | Base interne / support limité au-delà de Kr |
| **Densités promoléculaires** | Sphériques isolées (Multiwfn) | Sphériques pré-tabulées de Thakkar (NoSpherA2) | Calculées *on-the-fly* dans la même base |
| **Grille d'intégration** | Gauss–Chebyshev ($P$) × Lebedev ($L$) | Grilles sphériques de Becke / Lebedev | Grilles de Becke / Treutler–Ahlrichs |
| **Sortie exploitable** | $f_j^{\text{Python}}(\vec{Q})$ | Table texte standard **`.tsc`** de $f_j(h, k, l)$ | Couplée au moteur de raffinement interne |

En fixant la géométrie, la méthode quantique et la base `6-311G(d,p)` entre ChemCompute et ORCA, tout écart résiduel sur $f_j(\vec{Q})$ mesure **uniquement** la précision de notre quadrature numérique ($P \in [50, 100]$, ordres de Lebedev disponibles $L \in \{29, 53, 101\}$) et de nos poids de Hirshfeld $\omega_j(\vec{r})$.

---

## 4. Validation découplée en deux étapes indépendantes

Le format `.tsc` produit par NoSpherA2 permet de séparer proprement la vérification numérique de l'analyse physique :

1. **Étape 1 — Validation numérique (`Atome` vs ORCA + NoSpherA2) :**
   - Vérification de la conservation de charge totale : $\sum_{j=1}^8 f_j(\vec{Q}=\vec{0}) = 32\ e^-$.
   - Comparaison directe réflexion par réflexion entre $f_j^{\text{Python}}(h, k, l)$ et les valeurs complexes du fichier `.tsc` de référence.
2. **Étape 2 — Analyse physique ($\Delta\rho$ vs données expérimentales `.hkl`) :**
   - Une fois la justesse numérique validée, la densité résiduelle $\Delta\rho(\vec{r}) = \rho_{\text{exp}}(\vec{r}) - \rho_{\text{rec}}(\vec{r})$ calculée face aux mesures synchrotron de Birkedal *et al.* (2004) pourra être interprétée physiquement (effets de polarisation cristalline, liaisons hydrogène $\text{N}-\text{H}\cdots\text{O}$ et anharmonicité thermique) sans doute sur un biais numérique de partitionnement.

---

## 5. Passage à la maille cristalline : périodicité, polarisation et points à vérifier

Placer la molécule dans une **suite périodique de mailles élémentaires** ($P\bar{4}2_1m$, 2 molécules = 16 atomes par maille) ne remet pas en cause le choix d'ORCA + NoSpherA2, mais impose de distinguer deux niveaux :

- **Périodicité géométrique (identique des deux côtés) :** notre pipeline Python et ORCA + NoSpherA2 (sans charges de cluster) construisent le cristal de la même manière — ils calculent les facteurs de diffusion asphériques $f_j(\mathbf{G}_{hkl})$ d'une molécule isolée, puis les répliquent par symétrie dans la maille élémentaire périodique pour former $F(h,k,l) = \sum_{j=1}^{16} f_j(\mathbf{G}_{hkl})\,T_j(\mathbf{G}_{hkl})\,e^{2\pi i\,\mathbf{G}_{hkl}\cdot\mathbf{r}_j}$.
- **Polarisation cristalline (absente en molécule isolée) :** la simple réplication périodique ne modifie pas le nuage électronique interne de la molécule, contrairement au vrai cristal d'urée (où les liaisons hydrogène $\text{N}-\text{H}\cdots\text{O}$ polarisent la densité et allongent la liaison $\text{C=O}$ de $1{,}217\text{ \AA}$ en phase gaz à $1{,}256\text{ \AA}$ dans le cristal).

### Points à vérifier lors de la mise en place du benchmark
- [ ] **Charges de cluster désactivées pour l'Étape 1 :** vérifier dans NoSpherA2 que le champ de charges ponctuelles/dipôles cristallins est bien désactivé afin de comparer deux modèles sans polarisation.
- [ ] **Géométrie strictement identique entre `.wfx` et `.cif` :** vérifier que la géométrie moléculaire utilisée dans ORCA + NoSpherA2 coïncide exactement avec celle de [`Multiwfn_Data/urea.txt`](Multiwfn_Data/urea.txt) (ne pas mélanger la géométrie gaz à $\text{C=O} = 1{,}217\text{ \AA}$ avec la géométrie cristal à $1{,}256\text{ \AA}$).
- [ ] **Même méthode quantique et convention de base :** vérifier l'accord sur l'énergie SCF entre ChemCompute (`THE HF ENERGY = -225.336415 Ha` dans `urea.txt`, 160 primitives `6d`) et ORCA (`RHF / 6-311G(d,p)`, attention `5d` vs `6d`).
- [ ] **Option pour l'Étape 2 (analyse physique) :** une fois le code validé en molécule isolée, il reste possible de lancer un **second** calcul ORCA + NoSpherA2 en activant les charges de cluster pour quantifier séparément l'impact de la polarisation cristalline sur $f_j(\mathbf{G}_{hkl})$ et $\Delta\rho(\vec{r})$.
