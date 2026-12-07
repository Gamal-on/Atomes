# Intégration de l'anharmonicité thermique dans le projet `Atome`

> **En bref :** L'anharmonicité thermique s'intègre **uniquement** dans le facteur de Debye–Waller $T_j(\mathbf{h})$ lors de la reconstruction des facteurs de structure dynamiques $F_{\text{dyn}}(h,k,l)$ (`Structure_Factors/`). Elle repose sur le **développement de Gram–Charlier** (ordres 3 et 4) et ne modifie ni vos facteurs de diffusion asphériques $f_j(\mathbf{G}_{hkl})$ (`Grid/`, `Partitioning/`, ou `.tsc` de NoSpherA2), ni la formule de synthèse de Fourier de [`Residual_Densities/Calcul 3D Grid.py`](Residual_Densities/Calcul%203D%20Grid.py).

---

## 1. Place de l'anharmonicité dans la chaîne de calcul

Comme rappelé dans [`JUSTIFICATION_BENCHMARK_HAR.md`](JUSTIFICATION_BENCHMARK_HAR.md), le facteur de structure dynamique de la maille d'urée ($P\bar{4}2_1m$, 16 atomes) s'écrit :

$$F_{\text{dyn}}(\mathbf{h}) = \sum_{j=1}^{16} f_j(\mathbf{G}_{hkl})\, T_j(\mathbf{h})\, e^{2\pi i\,\mathbf{h}\cdot\mathbf{r}_j}$$

- **$f_j(\mathbf{G}_{hkl})$** porte l'information **électronique statique** (partitionnement de Hirshfeld de la densité quantique).
- **$T_j(\mathbf{h})$** porte l'information **dynamique nucléaire** (transformée de Fourier de la fonction de densité de probabilité — *PDF* — de déplacement thermique $p_j(\mathbf{u})$ autour de la position d'équilibre $\mathbf{r}_j$).

Dans l'approximation **harmonique** actuelle (tenseurs ADP d'ordre 2 $U_j^{pq}$ de [`Data_FS/FS Théorique + Phase.out`](Data_FS/FS%20Th%C3%A9orique%20%2B%20Phase.out)), on suppose $p_j(\mathbf{u})$ gaussienne :

$$T_j^{\text{harm}}(\mathbf{h}) = \exp\!\left(-2\pi^2 \sum_{p,q=1}^{3} h_p h_q\, a_p^* a_q^*\, U_j^{pq}\right)$$

---

## 2. Formalisme de Gram–Charlier (ordres 3 et 4)

Lorsque le potentiel vibratoire n'est plus purement quadratique (asymétrie des liaisons hydrogène $\text{N}-\text{H}\cdots\text{O}$, mouvements de libration moléculaire autour de l'axe $\text{C=O}$ dans l'urée), $p_j(\mathbf{u})$ s'écarte d'une gaussienne. Le formalisme standard en cristallographie (IUCr, Olex2, NoSpherA2, MoPro, JANA) consiste à développer $T_j(\mathbf{h})$ en **série de Gram–Charlier** :

$$T_j^{\text{anh}}(\mathbf{h}) = T_j^{\text{harm}}(\mathbf{h}) \left[ 1 + \frac{(2\pi i)^3}{3!} \sum_{p,q,r=1}^{3} C_j^{pqr}\, h_p h_q h_r + \frac{(2\pi i)^4}{4!} \sum_{p,q,r,s=1}^{3} D_j^{pqrs}\, h_p h_q h_r h_s \right]$$

### Signification physique des termes

| Ordre | Tenseur | Facteur pré-somme | Nature | Effet physique principal |
| :--- | :--- | :--- | :--- | :--- |
| **2** | $U_j^{pq}$ (ou $\beta_j^{pq}$) | $-2\pi^2$ (dans l'exp.) | Réel | Ellipsoïde thermique harmonique (gaussien), 6 param. max |
| **3** | $C_j^{pqr}$ | $\frac{(2\pi i)^3}{6} = -\frac{4}{3}\pi^3 i$ | **Imaginaire pur** | Asymétrie (*skewness*) du potentiel — pertinent en $P\bar{4}2_1m$ (non centrosymétrique), 10 param. indépendants max |
| **4** | $D_j^{pqrs}$ | $\frac{(2\pi i)^4}{24} = +\frac{2}{3}\pi^4$ | **Réel** | Aplatissement (*kurtosis*) et librations curvilignes, 15 param. indépendants max |

> **Remarque sur les atomes d'hydrogène :** Aux rayons X, la diffusion des atomes `H` décroît très vite avec $\sin\theta/\lambda$ et ne permet pas de contraindre fiablement des tenseurs d'ordre 3 ou 4. Sur l'urée, l'anharmonicité est introduite en priorité sur **`O`** et **`N`** (éventuellement **`C`**), comme dans l'étude de référence de Birkedal *et al.* (2004).

---

## 3. Contraintes de symétrie dans $P\bar{4}2_1m$

Comme déjà mis en évidence dans [`Residual_Densities/EXPLICATION_CALCUL_3D.md`](Residual_Densities/EXPLICATION_CALCUL_3D.md) pour les tenseurs $U$ de la molécule B dans CRYSTAL14, la symétrie du groupe d'espace $P\bar{4}2_1m$ impose **deux règles strictes** :

1. **Contraintes de symétrie de site** sur l'unité asymétrique (5 atomes) :
   - `C1` et `O1` occupent la position de Wyckoff $2c$ (symétrie ponctuelle $mm2$).
   - `N1`, `H1`, `H2` occupent la position de Wyckoff $4e$ (plan miroir $m$).
   - L'invariance des tenseurs sous le groupe de site annule de nombreuses composantes de $C^{pqr}$ et $D^{pqrs}$ et impose des relations d'égalité, ce qui limite drastiquement le nombre de paramètres libres et évite le surapprentissage.
2. **Propagation aux 16 atomes de la maille** par les 8 matrices de rotation $R_g$ de $P\bar{4}2_1m$ :
   - Ordre 2 : $U' = R_g\, U\, R_g^T$
   - Ordre 3 : $C'^{ijk} = \sum_{p,q,r} (R_g)_{ip}\,(R_g)_{jq}\,(R_g)_{kr}\, C^{pqr}$
   - Ordre 4 : $D'^{ijkl} = \sum_{p,q,r,s} (R_g)_{ip}\,(R_g)_{jq}\,(R_g)_{kr}\,(R_g)_{ls}\, D^{pqrs}$

### Implémentation vectorisée en Python / NumPy

```python
import numpy as np


def rotate_tensors(
    U: np.ndarray,
    R: np.ndarray,
    C: np.ndarray | None = None,
    D: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray | None, np.ndarray | None]:
    """Applique une matrice de rotation R (3, 3) aux tenseurs d'ordres 2, 3 et 4."""
    U_rot = R @ U @ R.T
    C_rot = np.einsum("ip,jq,kr,pqr->ijk", R, R, R, C) if C is not None else None
    D_rot = (
        np.einsum("ip,jq,kr,ls,pqrs->ijkl", R, R, R, R, D) if D is not None else None
    )
    return U_rot, C_rot, D_rot


def debye_waller_gram_charlier(
    hkl: np.ndarray,
    beta: np.ndarray,
    C: np.ndarray | None = None,
    D: np.ndarray | None = None,
) -> np.ndarray:
    """Calcule T_j(h) avec développement de Gram-Charlier sur hkl de forme (M, 3)."""
    quad = np.einsum("mi,ij,mj->m", hkl, beta, hkl)
    T_harm = np.exp(-quad)

    corr = np.ones(len(hkl), dtype=np.complex128)
    if C is not None:
        corr += ((2j * np.pi) ** 3 / 6.0) * np.einsum(
            "pqr,mp,mq,mr->m", C, hkl, hkl, hkl
        )
    if D is not None:
        corr += ((2j * np.pi) ** 4 / 24.0) * np.einsum(
            "pqrs,mp,mq,mr,ms->m", D, hkl, hkl, hkl, hkl
        )
    return T_harm * corr
```

---

## 4. Comment obtenir les coefficients $C_j^{pqr}$ et $D_j^{pqrs}$ ?

### Piste A — Raffinement HAR anharmonique via Olex2 + NoSpherA2 *(recommandée)*

Directement cohérente avec [`PLAN_BENCHMARK_ORCA_NOSPHERA2.md`](PLAN_BENCHMARK_ORCA_NOSPHERA2.md) :

1. Charger la table de facteurs de diffusion asphériques `.tsc` (issue d'ORCA + NoSpherA2) et les réflexions expérimentales [`Data_FS/FS expérimentaux.hkl`](Data_FS/FS%20exp%C3%A9rimentaux.hkl) dans **Olex2**.
2. Lancer un raffinement `olex2.refine` en activant l'anharmonicité (`anharm` ordre 3 puis éventuellement ordre 4 sur `O1` et `N1`).
3. `olex2.refine` applique automatiquement les contraintes de symétrie de site de $P\bar{4}2_1m$, fournit les incertitudes $\sigma$ sur chaque paramètre et exporte les coefficients dans le `.cif` (boucles `_atom_site_anharm_GC_C_*` et `_atom_site_anharm_GC_D_*`).
4. Parser ce `.cif` en Python pour alimenter `Structure_Factors/`.

### Piste B — Raffinement direct par moindres carrés en Python (`scipy.optimize.least_squares`)

1. Fixer les $f_j(\mathbf{G}_{hkl})$ (issus de votre pipeline `Grid/` + `Partitioning/` ou du `.tsc`).
2. Paramétrer les composantes indépendantes $(U_j, C_j, D_j)$ de l'unité asymétrique (en respectant la symétrie de site) et le facteur d'échelle $k$.
3. Minimiser $\sum_{\mathbf{h}} w_{\mathbf{h}} \big(|F_{\text{obs}}(\mathbf{h})|^2 - k^2 |F_{\text{calc}}(\mathbf{h})|^2\big)^2$ face à `FS expérimentaux.hkl`.

*Avantage :* 100 % autonome dans le dépôt Python et très pédagogique ; demande en contrepartie d'écrire explicitement la table des contraintes de site pour `C1`, `O1` et `N1`.

---

## 5. Plan d'intégration dans l'arborescence `Atome`

1. **`Structure_Factors/thermal_factors.py` (nouveau module)** :
   - `rotate_tensors`, `debye_waller_harmonic`, `debye_waller_gram_charlier`.
   - Parseur optionnel des blocs `_atom_site_anharm_GC_*` d'un `.cif` généré par Olex2.
2. **Assemblage de $F_{\text{dyn}}(\mathbf{h})$ (`Structure_Factors/`)** :
   - Exposer un booléen `anharmonic: bool = False` afin de comparer *ceteris paribus* le modèle harmonique et le modèle anharmonique sur les mêmes réflexions et les mêmes $f_j(\mathbf{G}_{hkl})$.
3. **Cartes de densité résiduelle (`Residual_Densities/`)** :
   - Injecter les deux dictionnaires `F_dyn` (harmonique vs anharmonique) dans [`Calcul 3D Grid.py`](Residual_Densities/Calcul%203D%20Grid.py) face à `FS_expérimentaux` (avec facteur d'échelle $k$ et appariement de Friedel documentés dans [`EXPLICATION_CALCUL_3D.md`](Residual_Densities/EXPLICATION_CALCUL_3D.md)).
   - Visualiser dans [`Plot 3D.py`](Residual_Densities/Plot%203D.py) la réduction des motifs résiduels quadrupolaires/octupolaires (« *shashlik* ») autour de `O` et `N`.

---

## 6. Prérequis et critères de validation physique

Avant d'interpréter les paramètres anharmoniques, il est essentiel de respecter deux garde-fous :

1. **Corriger d'abord les biais systématiques déjà identifiés** (voir [`EXPLICATION_CALCUL_3D.md`](Residual_Densities/EXPLICATION_CALCUL_3D.md)) :
   - rotation exacte des ADP harmoniques $U_j$ sur la molécule B,
   - cohérence de température (`123 K` pour les données synchrotron de Birkedal *et al.* vs `148 K` dans la sortie CRYSTAL14),
   - géométrie et polarisation cristallines (liaison $\text{C=O}$ à $1{,}256\text{ \AA}$ vs $1{,}217\text{ \AA}$ en phase gaz).
   - *Sinon, les coefficients $C$ et $D$ absorberont artificiellement ces erreurs systématiques au lieu de décrire une véritable anharmonicité.*
2. **Vérifier la validité physique des tenseurs raffinés** :
   - **Critère de résolution (Kuhs, 1992)** : la résolution expérimentale de Birkedal *et al.* ($\sin\theta/\lambda = 1{,}44\text{ \AA}^{-1}$) est excellente et largement suffisante pour résoudre l'ordre 3 (voire l'ordre 4) sur O et N.
   - **Significativité statistique** : ne conserver que les termes dépassant $3\sigma$ et vérifier une diminution réelle de $R_1$, $wR_2$ et des extrema $\Delta\rho_{\max/\min}$.
   - **Positivité de la PDF** : vérifier que la densité de probabilité nucléaire $p_j(\mathbf{u})$ (transformée de Fourier inverse de $T_j^{\text{anh}}$) ne présente pas de lobes négatifs physiquement aberrants autour des noyaux.

---

## 7. Thèses de doctorat et références scientifiques

### Thèses de doctorat

1. **Florian Kleemiss** (2021) — *Development of Quantum-Crystallographic Methods for Chemical and Biochemical Applications*, Thèse de doctorat (PhD), Universität Bremen / Universität Bern.
   - *Pourquoi la lire :* Thèse fondatrice de **NoSpherA2** dans Olex2. Elle détaille l'architecture du *Hirshfeld Atom Refinement* (fichiers `.tsc`), le couplage avec `olex2.refine` et l'intégration du raffinement anharmonique par développement de Gram–Charlier avec des facteurs de diffusion asphériques.
2. **Jens Lübben** (2017) — *The Role of Hydrogen Atoms and Thermal Displacement Parameters in Crystal Structure Refinement*, Thèse de doctorat (PhD), Georg-August-Universität Göttingen (groupe D. Stalke / R. Herbst-Irmer).
   - *Pourquoi la lire :* Analyse approfondie des paramètres de déplacement atomique (ADPs), du traitement des atomes d'hydrogène et de la modélisation anharmonique par séries de Gram–Charlier dans le cadre des études de densité de charge.
3. **Katharina Heike Luise Rachuy** (2026) — *Quantification of orbital population by experimental charge density and wave function methods*, Thèse de doctorat (PhD), Georg-August-Universität Göttingen (groupe D. Stalke).
   - *Pourquoi la lire :* Compare explicitement le traitement du désordre statique face aux mouvements anharmoniques modélisés par coefficients de Gram–Charlier d'ordres 3 et 4 en raffinement de densité de charge.
4. **Aurélie Rolle** (2005) — *Nouvelles phases dérivées de $\text{Ba}_2\text{In}_2\text{O}_5$ : compréhension des mécanismes de substitution et de diffusion des ions oxyde*, Thèse de doctorat (en français), Université Lille 1 / ENSCL.
   - *Pourquoi la lire :* Contient une présentation pédagogique en français de la fonction de densité de probabilité (PDF) anharmonique, du développement de Gram–Charlier et de son lien direct avec le facteur de structure.

*(Pour trouver d'autres thèses francophones sur le couplage densité électronique / Gram–Charlier — notamment issues du laboratoire CRM2 à l'Université de Lorraine / Nancy — rechercher `"Gram-Charlier" "densité électronique"` sur [theses.fr](https://www.theses.fr/).)*

### Articles fondateurs complémentaires

5. **H. Birkedal, D. Madsen, R. H. Mathiesen, K. Knudsen, H.-P. Weber, P. Pattison & D. Schwarzenbach** (2004), *The charge density of urea from synchrotron diffraction data*, *Acta Crystallographica Section A*, **60**(5), 371–381 — DOI : [10.1107/S0108767304015120](https://doi.org/10.1107/S0108767304015120).
   - *Lien direct avec `Atome` :* Source de vos données synchrotron sur l'urée à 123 K ; l'article applique explicitement des coefficients de Gram–Charlier d'ordre 3 sur `O` et `N`.
6. **W. F. Kuhs** (1992), *Generalized atomic displacements in crystallographic structure analysis*, *Acta Crystallographica Section A*, **48**(2), 80–98 — DOI : [10.1107/S0108767391009510](https://doi.org/10.1107/S0108767391009510).
   - *Référence théorique :* Formalisme complet des facteurs de Debye–Waller généralisés, séries de Gram–Charlier, critère de résolution minimale (critère de Kuhs) et calcul d'incertitude sur les cartes de PDF.
7. **R. Herbst-Irmer, J. Henn, J. J. Holstein, C. B. Hübschle, B. Dittrich, D. Stern, D. Kratzert & D. Stalke** (2013), *Anharmonic Motion in Experimental Charge Density Investigations*, *The Journal of Physical Chemistry A*, **117**(3), 633–641 — DOI : [10.1021/jp309985e](https://doi.org/10.1021/jp309985e).
   - *Guide pratique :* Comment diagnostiquer l'anharmonicité sur les cartes de densité résiduelle $\Delta\rho(\mathbf{r})$ (motifs caractéristiques autour des noyaux) et éviter le sur-paramétrage.
8. **F. Kleemiss *et al.*** (2021), *Accurate crystal structures and chemical properties from NoSpherA2*, *Chemical Science*, **12**, 1675–1692 — DOI : [10.1039/D0SC05526C](https://doi.org/10.1039/D0SC05526C).
   - *Référence logicielle :* Présentation de NoSpherA2 et démonstration du raffinement simultané asphérique (HAR) + anharmonique (Gram–Charlier) dans Olex2.
