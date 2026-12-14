# Le papier de Becke et le code

Comparaison faite le 2026-12-13 (voir becke-1988.md pour les équations).

## Ce qui est conforme

| papier | code |
|---|---|
| μ_ij = (r_i − r_j)/R_ij (éq. 11) | `becke_weights` : `mu = (d[:, None] - d[None, :]) / R` ; diagonale de R mise à 1 pour éviter 0/0, μ_ii est ignoré |
| ν = μ + a(1 − μ²), a = u/(u² − 1), u = (χ−1)/(χ+1), χ = R_i/R_j, borné à ±½ (A2-A6) | `size_adjustment(radii)` puis `nu = mu + a * (1 - mu**2)` |
| p(μ) = 3μ/2 − μ³/2 itéré k = 3 fois, s = ½(1 − f) (éq. 19-21) | `p(nu)` appelé `n_iter` fois (`BECKE_N_ITER = 3`) |
| P_i = Π_{j≠i} s_ij (éq. 13) | `s[idx, idx] = 1` pour exclure j = i, puis `s.prod(axis=1)` |
| w_i = P_i / Σ_m P_m (éq. 22) | `P / P.sum(axis=0)` |
| I = Σ_n ∫ w_n F | `total_weights` multiplie le poids de quadrature de chaque point par le poids de Becke **de l'atome auquel le point appartient** |
| r = r_m(1+x)/(1−x) (éq. 25), Gauss-Tchebychev 2e espèce | `gauss_chebyshev`, `radial_grid` |
| Lebedev | `lebedev` (fichiers φ, θ en degrés, poids de somme 1 multipliés par 4π) |
| Rayon de H : 0,35 Å | `BRAGG_SLATER_RADII_ANGSTROM['H'] = 0.35` |

Détail de la quadrature radiale : Gauss-Tchebychev de 2e espèce donne ∫ √(1−x²) g(x) dx ≈ Σ π/(n+1) sin²θ_i g(x_i). Pour intégrer f quelconque on pose g = f/√(1−x²), d'où le poids π/(n+1)·sin θ_i. La règle n'est exacte que pour √(1−x²) × polynôme : Σw_i vaut 1,99589 et non 2 pour n = 19, c'est normal. Jacobien : dr/dx = 2r_m/(1−x)². Le facteur r² des coordonnées sphériques est inclus dans le poids radial.

Signe de l'ajustement : si R_i > R_j, alors χ > 1, u > 0, a < 0, ν < μ, la frontière ν = 0 est à μ > 0, donc plus près de j : la cellule de i grandit. Vérifié numériquement (validation.md).

## Écarts avec le papier

1. **r_m de l'hydrogène** : le code applique ½ à tous les éléments (r_m(H) = 0,331 bohr). Becke n'applique pas le ½ pour H (0,661 bohr). Non tranché (decisions.md).
2. **Nombre de points radiaux** : 60 pour tous (passé de 19 à 60 le 2026-12-14 pour couvrir $q_{\max} = 9.59\text{ bohr}^{-1}$). Becke : 20 pour H, 25 pour C, N, O, et 10 de plus pour l'atome central (C dans l'urée). `generate_grid` accepte un nombre par élément via `N_RADIAL`.
3. **Points angulaires** : Lebedev ordre 53 (974 directions) pour tous, bien plus que les 50 à 194 du papier. Pas de raffinement pour l'atome central (un ordre par élément n'est pas encore possible).
4. **Quantité intégrée** : Becke a calibré ses règles pour des intégrales sans oscillation (charge, énergies). Les facteurs de diffusion oscillent avec q : avec 19 à 25 points radiaux, l'erreur sur f_j est grande aux grands q ; il en faut 40 à 80 (validation.md).

## Tests du papier que l'on peut reproduire

Becke intègre des **promolécules** : on peut faire de même sur l'urée. ∫ ρ_promolécule doit donner 32 électrons (C 6 + O 8 + 2 × N 7 + 4 × H 1). Vérifié le 2026-12-14 sur les nouvelles densités Multiwfn (`N_RADIAL = 60`) : `32.0000016` électrons (et `32.0000028` pour la densité moléculaire, voir `validation.md`).
