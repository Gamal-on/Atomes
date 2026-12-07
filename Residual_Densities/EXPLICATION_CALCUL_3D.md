# Optimisation et corrections de `Calcul 3D Grid.py` (et `Calcul 2D + Plot.py`)

Ce document explique les modifications apportées à [`Calcul 3D Grid.py`](Calcul%203D%20Grid.py) (et les corrections de transformée de Fourier également appliquées dans [`Calcul 2D + Plot.py`](Calcul%202D%20%2B%20Plot.py)).

---

## 1. Pourquoi une seule maille $[0, a) \times [0, b) \times [0, c)$ suffit

La densité résiduelle est calculée par série de Fourier sur des indices de Miller entiers $(h, k, l) \in \mathbb{Z}^3$ :

$$\Delta\rho(\mathbf{r}) = \frac{1}{V} \operatorname{Re} \sum_{h,k,l} \Delta F_{hkl}\, e^{+2\pi i\,\mathbf{G}_{hkl}\cdot\mathbf{r}}$$

Or, pour tout vecteur de translation du réseau direct $\mathbf{R} = n_1 \mathbf{a}_1 + n_2 \mathbf{a}_2 + n_3 \mathbf{a}_3$ ($n_1, n_2, n_3 \in \mathbb{Z}$), on a par définition du réseau réciproque :

$$\mathbf{G}_{hkl} \cdot \mathbf{R} = h n_1 + k n_2 + l n_3 \in \mathbb{Z} \implies e^{-2\pi i\,\mathbf{G}_{hkl}\cdot(\mathbf{r} + \mathbf{R})} = e^{-2\pi i\,\mathbf{G}_{hkl}\cdot\mathbf{r}}$$

Cela reste vrai **même avec des facteurs de structure expérimentaux** $F_{\text{obs}}(h, k, l)$ : tant que la somme porte sur des indices $(h, k, l)$ entiers, $\Delta\rho(\mathbf{r})$ est strictement périodique de période $(a, b, c)$.

### Pourquoi l'ancienne grille semblait varier d'une maille à l'autre

- L'ancien script calculait sur $[-14a, 14a) \times [-14b, 14b) \times [-14c, 14c)$, soit $28 \times 28 \times 28 = 21\,952$ mailles répétées (~3,25 millions de points au pas de `1 Å`).
- Comme les paramètres de maille ($a = b = 5{,}578\text{ \AA}$, $c = 4{,}686\text{ \AA}$) ne sont pas des multiples entiers de `1 Å`, un pas fixe de `1 Å` n'échantillonne pas les mêmes coordonnées fractionnaires d'une maille à l'autre.
- Trouver un maximum dans une maille éloignée provenait uniquement de ce **décalage de phase entre mailles** (couplé au sous-échantillonnage), et non d'une différence physique entre mailles.

---

## 2. Choix du pas : périodicité exacte, finesse et critère de Shannon

Dans [`Calcul 3D Grid.py`](Calcul%203D%20Grid.py#L107-L150), la grille est maintenant construite sur une seule maille $[0, a) \times [0, b) \times [0, c)$ via la fonction `nb_points_periodique` et `np.linspace(..., endpoint=False)` :

1. **Périodicité exacte** :
   - Le pas est défini comme une fraction entière exacte de chaque paramètre de maille :
     $$\Delta x = \frac{a}{N_x}, \quad \Delta y = \frac{b}{N_y}, \quad \Delta z = \frac{c}{N_z}$$
   - `endpoint=False` évite de dupliquer le plan de bord ($x = a \equiv 0$) et garantit un raccordement périodique exact sans dérive numérique.

2. **Critère de Shannon et finesse d'échantillonnage** :
   - Les indices maximaux présents dans `common_keys` sont $h_{\max} = 16$, $k_{\max} = 16$, $l_{\max} = 13$.
   - Les pas limites de Shannon associés sont $\frac{a}{2h_{\max}} \approx 0{,}1743\text{ \AA}$ (selon $x, y$) et $\frac{c}{2l_{\max}} \approx 0{,}1802\text{ \AA}$ (selon $z$).
   - `nb_points_periodique(..., pas_cible=0.10)` impose un pas $\le \min(0{,}10\text{ \AA},\ 0{,}99 \times \text{pas}_{\text{Shannon}})$, puis arrondit $N$ au **nombre pair** supérieur afin de tomber exactement sur les positions fractionnaires $0$ et $1/2$ (plans de symétrie à $x=0$, $y=b/2=2{,}789\text{ \AA}$, etc.).
   - Dimensions obtenues sur l'urée :
     - **$N_x \times N_y \times N_z = 56 \times 56 \times 48 = 150\,528$ points**
     - **Pas réels : `dx = 0.0996 Å`, `dy = 0.0996 Å`, `dz = 0.0976 Å`** (~1,75× plus fin que la limite de Shannon).

3. **Affichage complet dans `Plot 3D.py`** :
   - [`Plot 3D.py`](Plot%203D.py) fixe un seuil de sous-échantillonnage à `n_max = 200_000`.
   - Avec `150 528` points (`< 200 000`), la totalité de la grille est affichée sans aucun sous-échantillonnage aléatoire.

---

## 3. Corrections de la transformée de Fourier (`Calcul 3D Grid.py` et `Calcul 2D + Plot.py`)

1. **Signe `+2π` de la transformée de Fourier inverse** :
   - Les deux scripts utilisaient `-2 * np.pi * (G · r)` au lieu de `+2 * np.pi * (G · r)`, ce qui reconstruisait la carte inversée $\Delta\rho(-\mathbf{r})$. Comme le groupe d'espace $P\bar{4}2_1m$ de l'urée est non centrosymétrique, les pics ne se superposaient pas aux positions réelles des atomes.
   - Le signe a été corrigé en `+2j * np.pi` dans [`Calcul 3D Grid.py`](Calcul%203D%20Grid.py#L156-L158) et `+2 * np.pi` dans [`Calcul 2D + Plot.py`](Calcul%202D%20%2B%20Plot.py#L290).

2. **Prise en compte du demi-espace réciproque $l > 0$ (symétrie de Friedel)** :
   - `FS_théorique_statique` et `FS_théorique_dynamique` ne contiennent que $l \in [0, 13]$ : les paires $(h,k,0)$ et $(-h,-k,0)$ sont toutes présentes pour $l=0$, tandis que les conjuguées $(-h,-k,-l)$ sont absentes pour $l > 0$.
   - Chaque réflexion dont le conjugué de Friedel `(-h, -k, -l)` est absent de `common_keys` reçoit désormais un facteur `poids_friedel = 2.0` (et `1.0` sinon) dans [`Calcul 3D Grid.py`](Calcul%203D%20Grid.py#L97-L99) et [`Calcul 2D + Plot.py`](Calcul%202D%20%2B%20Plot.py#L263-L265), ce qui est mathématiquement équivalent à ajouter $F(-h,-k,-l) = F^*(h,k,l)$ avant de prendre la partie réelle.

---

## 4. Accélération du calcul (séparabilité des exponentielles 1D)

Dans [`Calcul 3D Grid.py`](Calcul%203D%20Grid.py#L154-L162), au lieu d'évaluer `np.exp` sur 7 701 grilles 3D complètes dans une boucle Python, on exploite la factorisation de l'exponentielle sur une grille cartésienne régulière :

$$e^{+2\pi i (x G_x + y G_y + z G_z)} = e^{+2\pi i x G_x} \cdot e^{+2\pi i y G_y} \cdot e^{+2\pi i z G_z}$$

- On précalcule uniquement trois matrices 1D : `Ex (Nx, M)`, `Ey (Ny, M)` et `Ez (Nz, M)` (avec $M = 7\,701$ réflexions).
- Chaque tranche `iz` est ensuite sommée par produit matriciel BLAS :
  `Delta_rho_grid[:, :, iz] = Ex @ (Ey * (F_hkl * Ez[iz])).T`
- Cette formulation est mathématiquement identique à l'ancienne boucle et reste valable pour toute géométrie de maille (`a1, a2, a3` / `b1, b2, b3`).

---

## 5. Résultats observés après exécution

Lors de l'exécution de `Calcul 3D Grid.py` puis de `Plot 3D.py` sur le jeu théorique actuel (`FS_théorique_statique` et `FS_théorique_dynamique`) :

- Grille générée : `56×56×48 = 150528 points` (`dx = 0.0996 Å`, `dy = 0.0996 Å`, `dz = 0.0976 Å`), calculée sur `7701` réflexions.
- Minimum : `-16.5937 e/Å³`
- Maximum : `+89.623509 e/Å³` à l'indice `(0, 28, 29)`, soit `(x = 0.000, y = 2.789, z = 2.831) Å` (directement au voisinage de l'atome d'oxygène `O3` de la molécule A, situé en `(0.000, 2.789, 2.794) Å`).
- Fichier généré : `Residual_Densities/delta_rho_flat.npz` (`150 528` points chargés et affichés dans `Plot 3D.py`).
- Vérification sur `Calcul 2D + Plot.py` (molécule A, maille `(0, 0, 0)`) : maximum à `+94.05902 e/Å³`, minimum à `-11.82336 e/Å³` sur `336 × 336` points (`0.05 Å`).

---

## 6. Éléments conservés intacts pour l'assemblage ultérieur

Conformément au choix actuel du projet, les points suivants n'ont **pas** été modifiés :
- La sélection théorique uniquement (`# & set(FS_expérimentaux)` toujours commenté, `1` réflexion absente d'un dictionnaire ignorée).
- Le calcul d'amplitude `(amp_stat - amp_dyn) * np.exp(1j * phi)` (conservé volontairement comme gabarit de test pour la synthèse de Fourier finale avec amplitudes expérimentales sans phase).
- Tous les autres fichiers du dépôt (`Plot 3D.py`, `Grid/`, `Partitioning/`, etc.).

---

## 7. Passage prévu aux données expérimentales (`|F_stat|` $\to$ `|F_exp|`)

Lors de l'assemblage final avec [`FS_expérimentaux_dict.py`](FS_exp%C3%A9rimentaux_dict.py), l'objectif est de **remplacer `|F_stat|` par `|F_exp|`** (et non `|F_dyn|`) dans la formule existante :

$$\Delta\rho(\mathbf{r}) = \frac{1}{V} \operatorname{Re} \sum_{h,k,l} \left(\frac{|F_{\text{exp}}|}{k} - |F_{\text{dyn}}|\right) e^{i\varphi_{\text{dyn}}}\, e^{+2\pi i\,\mathbf{G}\cdot\mathbf{r}}$$

*(où $|F_{\text{dyn}}|$ et $\varphi_{\text{dyn}}$ proviendront à terme de `FS_théorique_dynamique` ou du facteur de structure dynamique reconstruit en Python).*

### Pourquoi ce choix corrige l'ordre de grandeur (~90 e/Å³ $\to$ quelques dixièmes de e/Å³)
- Actuellement, `|F_stat| - |F_dyn|` soustrait une densité **statique** (0 K, pic $1s$ de `O3` à `141,61 e/Å³` tronqué à $d_{\min} = 0{,}347\text{ \AA}$) à une densité **dynamique** (148 K, `50,77 e/Å³`), ce qui mesure l'effet de l'agitation thermique sur les cœurs atomiques (`+86,94` à `+94,06 e/Å³`).
- En remplaçant `|F_stat|` par `|F_exp| / k`, les deux termes sont **dynamiques** : l'agitation thermique des électrons de cœur est présente des deux côtés, ce qui correspond à une véritable carte de densité résiduelle.

### Points d'attention identifiés sur `FS_expérimentaux` et `FS Théorique + Phase.out`
1. **Appariement par symétrie / Friedel** :
   - `FS_expérimentaux` (`1045` réflexions) couvre le secteur $h \in [-15, 15],\, k \in [-15, 0],\, l \in [-13, 0]$, alors que `FS_théorique_*` (`7702` réflexions) couvre l'hémisphère $l \in [0, 13]$.
   - Une intersection directe des clés ne retient que **`98` réflexions** ($l=0$). En passant par les conjuguées de Friedel `(-h, -k, -l)` (avec phase $-\varphi_{\text{dyn}}$ si l'on reste en $l \le 0$), **`1044 / 1045`** réflexions matchent ; en dépliant par les 8 opérations de symétrie de $P\bar{4}2_1m$, **`7173 / 7701`** réflexions de l'hémisphère sont couvertes.
2. **Facteur d'échelle et température** :
   - Les valeurs expérimentales $F_{\text{exp}}^2$ sont sur une échelle relative : le facteur d'échelle optimal $k$ entre $\sqrt{F_{\text{exp}}^2}$ et $|F_{\text{dyn}}|$ vaut **$k \approx 3{,}14\text{–}3{,}19$**.
   - `FS_expérimentaux` correspond à des mesures à **123 K** (Birkedal et al., 2004), tandis que [`FS Théorique + Phase.out`](../Data_FS/FS%20Th%C3%A9orique%20%2B%20Phase.out) a été calculé à **148 K**.
3. **Gestion des intensités négatives et du bruit** :
   - `FS_expérimentaux` contient **`53` réflexions avec $F_{\text{exp}}^2 < 0$** (bruit statistique aux grands angles) et `288` réflexions avec $\sigma(F^2) > 1{,}0$ (`817 / 1044` vérifient $F^2 > 3\sigma$). Il faut filtrer ou traiter ces cas avant d'appliquer `np.sqrt(...)`.
4. **Tenseurs ADP non tournés sur la molécule B dans CRYSTAL14** :
   - Dans [`FS Théorique + Phase.out`](../Data_FS/FS%20Th%C3%A9orique%20%2B%20Phase.out#L158-L252), les atomes de la molécule B (`ATOM 7, 8` pour N et `11, 12, 15, 16` pour H) ont reçu les mêmes tenseurs ADP que la molécule A sans rotation par l'axe $\bar{4}$ (ex. $U_{12} = -157$ au lieu de $+157 \times 10^{-4}\text{ \AA}^2$), ce qui brise la symétrie tétragonale de `FS_théorique_dynamique` (ex. `(-4, -6, 0) = 1.09` vs `(-4, 6, 0) = 2.835`) et élève le facteur $R_1$ face à `FS_expérimentaux` (`12,48 %` pour $F^2 > 3\sigma$).
   - Lors de l'assemblage avec votre propre reconstruction du facteur de structure (`Structure_Factors/`), appliquer la rotation exacte $U_j = R_j U_0 R_j^T$ pour chaque opération de $P\bar{4}2_1m$ corrigera ce biais.
