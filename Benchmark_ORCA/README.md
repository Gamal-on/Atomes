# Notice — Benchmark HAR (ORCA 6.1.1 + NoSpherA2 vs Tonto)

Ce dossier fournit la **table de référence numérique** des facteurs de diffusion asphériques $f_j(h, k, l)$ de l'urée isolée, ainsi que les outils Python pour comparer directement les sorties du pipeline `Atome` (`dict_atom["f_j"]`) à un logiciel de cristallographie quantique reconnu.

---

## 1. Pourquoi ORCA + NoSpherA2 plutôt que Tonto ?

La justification complète figure dans [`../JUSTIFICATION_BENCHMARK_HAR.md`](../JUSTIFICATION_BENCHMARK_HAR.md). En résumé :
- **ORCA** résout uniquement la fonction d'onde électronique (ici en **molécule isolée** dans le vide, exactement comme le calcul ChemCompute de `Multiwfn_Data/urea.txt`).
- **NoSpherA2** effectue le **partitionnement de Hirshfeld** (densités promoléculaires sphériques de Thakkar) et exporte directement la table texte **`.tsc`** de $f_j(h, k, l)$ sans champ cristallin parasite (`SC-ECP` désactivé).
- **Tonto** est l'outil historique tout-en-un du HAR, généralement utilisé avec un amas de charges cristallines (polarisation), ce qui mélangerait erreurs numériques de quadrature et effets physiques de polarisation.

---

## 2. Découverte importante sur la méthode quantique de `Multiwfn_Data/urea.txt`

Lors de la reproduction sous **ORCA 6.1.1** avec les coordonnées exactes de `Multiwfn_Data/urea.txt` :

| Calcul | Niveau théorique | Énergie totale (Ha) | Écart vs `urea.txt` |
| :--- | :--- | ---: | ---: |
| `Multiwfn_Data/urea.txt` | Étiqueté `THE HF ENERGY` (format `.wfn`) | `-225.33641517` | référence |
| ORCA 6.1.1 (`RHF`) | `RHF / 6-311G(d,p)` | `-224.05075050` | `+1.2857 Ha` |
| ORCA 6.1.1 (`B3LYP`, VWN5) | `B3LYP / 6-311G(d,p)` | `-225.21787968` | `+0.1185 Ha` |
| **ORCA 6.1.1 (`B3LYP/G`, VWN3)** | **`B3LYP/G / 6-311G(d,p)`** | **`-225.33673771`** | **`-0.00032 Ha` (0,32 mHa)** |

Le fichier `Multiwfn_Data/urea.txt` provient donc d'un calcul **DFT B3LYP/G / 6-311G(d,p)** (le format `.wfn` imprime toujours le libellé fixe `THE HF ENERGY =`). Le très faible résidu de 0,32 mHa vient de la différence usuelle `5d` (sphérique, défaut ORCA) vs `6d` (cartésien, ChemCompute/GAMESS).

---

## 3. Protocole exécuté et résultats

- **ORCA** : version `6.1.1`, mot-clé `! B3LYP/G 6-311G(d,p) TightSCF Aim`, temps de calcul ~8 s.
  - Entrée : [`orca/urea_b3lyp_g_aligned.inp`](orca/urea_b3lyp_g_aligned.inp)
  - Fonction d'onde : [`orca/urea_b3lyp_g_aligned.wfx`](orca/urea_b3lyp_g_aligned.wfx) (8 noyaux, 16 MOs, 32 électrons, $E = -225{,}336751\text{ Ha}$).
- **Alignement molécule $\to$ cristal** : [`prepare_cif.py`](prepare_cif.py) applique la rotation rigide exacte autour de $z$ de $-45^\circ$ + translation vers la molécule A de $P\bar{4}2_1m$ ($a = b = 5{,}578\text{ \AA}$, $c = 4{,}686\text{ \AA}$, $z_{\text{C}} = 0{,}3282$), sans modifier aucune distance ni angle interne.
  - Matrice de rotation $R_{\text{mol}\to\text{cristal}}$ enregistrée dans [`transform_meta.json`](transform_meta.json) :
    $$R_{\text{mol}\to\text{cristal}} = \begin{pmatrix} \frac{\sqrt{2}}{2} & \frac{\sqrt{2}}{2} & 0 \\ -\frac{\sqrt{2}}{2} & \frac{\sqrt{2}}{2} & 0 \\ 0 & 0 & 1 \end{pmatrix}$$
- **NoSpherA2** : `NoSpherA2.exe` (Olex2-1.5, build 2026-08-30), mode **molécule isolée** (Hirshfeld par défaut, `-acc 4`, 910 082 points de grille, 1,49 s).
  - Commande exacte (depuis `Benchmark_ORCA/nosphera2/`) :
    ```powershell
    & "C:\Program Files\Olex2-1.5\NoSpherA2.exe" -cif urea_gas_in_cell.cif -hkl urea_ref.hkl -wfn ..\orca\urea_b3lyp_g_aligned.wfx -acc 4 -old_tsc -tsc_labels
    ```
  - Table générée : [`nosphera2/urea_ref.tsc`](nosphera2/urea_ref.tsc) (1 045 réflexions expérimentales, 5 atomes uniques `C1 O1 N1 H1 H2`).
  - Charges de Hirshfeld : `C1 = +0.144`, `O1 = -0.350`, `N1 = -0.170`, `H1 = +0.142`, `H2 = +0.131` (somme sur les 8 atomes de la molécule = $32{,}000\ e^-$).

### Correspondance des labels (`Multiwfn_Data/urea.txt` $\leftrightarrow$ `urea_ref.tsc`)

| `urea.txt` (index) | `urea_ref.tsc` / CIF | Opération de symétrie $P\bar{4}2_1m$ |
| :--- | :--- | :--- |
| `C` (1) | `C1` | `x, y, z` |
| `O` (2) | `O1` | `x, y, z` |
| `N` (3) | `N1` | `x, y, z` |
| `H` (4) | `H1` | `x, y, z` |
| `H` (5) | `H2` | `x, y, z` |
| `N` (6) | `N1` | `1/2-y, 1/2-x, z` |
| `H` (7) | `H2` | `1/2-y, 1/2-x, z` |
| `H` (8) | `H1` | `1/2-y, 1/2-x, z` |

### Convention de phase de la transformée de Fourier
NoSpherA2 utilise la convention cristallographique standard :
$$f_j(\mathbf{h}) = \int \omega_j^{\text{H}}(\mathbf{r})\,\rho_{\text{mol}}(\mathbf{r})\,e^{+2\pi i\,\mathbf{h}\cdot(\mathbf{r}-\mathbf{r}_j)}\,d^3\mathbf{r}$$
Si votre code utilise le signe opposé ($e^{-2\pi i\,\mathbf{h}\cdot(\mathbf{r}-\mathbf{r}_j)}$), passez simplement `conjugate_computed=True` à `compare_with_tsc`.

---

## 4. Utilisation rapide en Python

```python
from Benchmark_ORCA.tsc_tools import compare_with_tsc, load_tsc, validate_tsc

tsc = load_tsc("Benchmark_ORCA/nosphera2/urea_ref.tsc")
print(validate_tsc(tsc))

# fj_computed : {(h, k, l): {"C1": complex, "O1": complex, "N1": complex, "H1": complex, "H2": complex}}
report = compare_with_tsc(fj_computed, tsc)
print(report["global"], report["per_atom"])
```

---

## 5. Résultats du benchmark interne (`Grid` + `Partitioning` + `Diffusion` vs NoSpherA2)

Après correction du passage degrés $\to$ radians des grilles de Lebedev dans `Grid/becke_grid.py` (`P = 50`, Lebedev ordre `29`, `r_m = 1.0 Bohr`, 120 800 points) :

- **Conservation de la charge totale** : $\int \rho_{\text{mol}}\,d^3\mathbf{r} = \mathbf{32{,}000006\ e^-}$ (erreur relative $1{,}9 \times 10^{-7}$).
- **Accord global sur les 1 045 réflexions** (`sign = +1`) :
  - $R(f_j) = \mathbf{0{,}29\ \%}$ (`0.00292`)
  - $\text{RMS}(\Delta f_j) = \mathbf{0{,}00476\ e^-}$
- **Accord par atome** :
  - `O1` : $R = 0{,}13\ \%$ ($\text{RMS} = 0{,}0027\ e^-$)
  - `C1` : $R = 0{,}17\ \%$ ($\text{RMS} = 0{,}0026\ e^-$)
  - `N1` : $R = 0{,}25\ \%$ ($\text{RMS} = 0{,}0069\ e^-$)
  - `H1` / `H2` : $\text{RMS} = 0{,}0050\ e^-$ (léger écart dû aux densités promoléculaires Multiwfn DFT vs Thakkar RHF).

---

## 6. Benchmark à la géométrie cristalline exacte de CRYSTAL14 (`urea_crystal_geom`)

Pour séparer l'effet de la déformation géométrique ($\text{C=O} = 1{,}256\text{ \AA}$, $\text{C–N} = 1{,}340\text{ \AA}$ dans le cristal vs $1{,}217\text{ \AA}$ / $1{,}376\text{ \AA}$ en phase gaz) de la polarisation cristalline pure, une seconde référence a été générée aux coordonnées exactes de CRYSTAL14 (148 K) :

- **ORCA 6.1.1** (`B3LYP/G / 6-311G(d,p)`) : [`orca/urea_crystal_geom.inp`](orca/urea_crystal_geom.inp) $\to$ [`orca/urea_crystal_geom.wfx`](orca/urea_crystal_geom.wfx), $E = -225{,}332432\text{ Ha}$ (+4,3 mHa d'énergie de déformation cristalline).
- **NoSpherA2** (`-acc 4`, molécule isolée) : [`nosphera2/urea_crystal_geom.cif`](nosphera2/urea_crystal_geom.cif) $\to$ [`nosphera2/urea_crystal_geom_ref.tsc`](nosphera2/urea_crystal_geom_ref.tsc) (1 045 réflexions, charges Hirshfeld : `C1 = +0.134`, `O1 = -0.382`, `N1 = -0.156`, `H1 = +0.150`, `H2 = +0.130`).
- **Validation du pipeline complet (`python main.py`)** sur les **1 044 réflexions** :
  - `Diffusion` Python vs NoSpherA2 : **$R(f_j) = 0{,}31\,\%$** ($\text{RMS} = 0{,}0049\ e^-$).
  - `Structure` statique ($T = 0\text{ K}$) vs **CRYSTAL14 statique** : **$R_1 = 0{,}54\,\%$**, **$R_{\text{complexe}} = 0{,}69\,\%$** (écart purement dû à la polarisation des liaisons hydrogène dans le cristal périodique).
  - `Structure` dynamique (ADP 148 K symétrisés $P\bar{4}2_1m$) vs **synchrotron Birkedal *et al.* (`.hkl`)** : **$R_1 = 2{,}55\,\%$** sur 988 réflexions.


