# Architecture

This page describes how the project is organized: the steps of the pipeline, what each folder reads and produces, and the conventions every module follows. For the arguments of a given function, see its docstring.

## Principles

- **One shared state.** Everything the pipeline computes is stored in a single `ProjectState` object, defined in [`state.py`](../state.py). Its docstrings list every field with its shape and unit: they are the reference, this page does not repeat them.
- **Only `main.py` writes into the state.** The other modules never import `state.py`: they receive plain dictionaries and arrays, and return their results. `main.py` stores them.
- **Atomic units everywhere**, as in Multiwfn: lengths in bohr, densities in e/bohr³.
- **Every choice lives in `parameters/`**: physical constants (`parameters/constants.py`) and the parameters to choose (`parameters/grid.py`: `LEBEDEV_ORDER`, `N_RADIAL` and `R_M` per element, `BRAGG_SLATER_RADII_ANGSTROM`, `BECKE_N_ITER`; `parameters/q_grid.py`: `Q_MAX`, `N_Q`). `main.py` reads them and passes them as arguments; the modules never pick a value themselves.
- **Atoms are identified by their number** (`1, 2, …`), as in the Multiwfn files. Every per-atom quantity is stored in `atom_dict[atom_num]`.

## Pipeline

```mermaid
flowchart TD
    MW[("multiwfn_data/<br>Multiwfn output")] --> E["1. extract_parameters<br>read geometry and densities"]
    E --> G["2. becke_grid<br>generate the grid"]
    G --> H["3. hirshfeld_partitioning<br>Hirshfeld weights"]
    H --> I["4. diffusion_factors<br>integration and scattering factors"]
    I --> S["5. Debye-Waller and structure factors<br>(to do)"]
    G -. "grid exported to Multiwfn,<br>densities computed on it" .-> MW
```

`main.py` runs the steps in this order. With the current grid (467 520 points), it takes about 25 s and 1.2 GB of memory.

| step | folder | function | reads | writes in `state` |
|---|---|---|---|---|
| 1 | `extract_parameters/` | `extract_centers_atoms` | `multiwfn_data/urea.txt` | `centers`, `atom_dict` (`element`, `Z`, `center`) |
| 1 | `extract_parameters/` | `load_electronic_density` | `multiwfn_data/Isolated_Densities/*.txt`, `atom_dict` | `atom_dict[n]['rho']` |
| 1 | `extract_parameters/` | `load_density_promolecule` | `multiwfn_data/urea_promolecule_density.txt` | `promolecule_density` |
| 2 | `becke_grid/` | `generate_grid` | `atom_dict` (`element`, `center`), `becke_grid/lebedev_*.txt` | `grid` (`points`, `cart_array`, `quadrature_weights`, `n_radial`, `r_m`, `lebedev_order`) |
| 2 | `extract_parameters/` | `verify_density_grid` | Multiwfn density files, `grid.points` | raises `ValueError` on coordinate mismatch |
| 3 | `hirshfeld_partitioning/` | `hirshfeld_weight` | `atom_dict` (`rho`), `promolecule_density` | `atom_dict[n]['hirshfeld_weight']` |
| 3 | `hirshfeld_partitioning/` | `calcul_final_densities` | `atom_dict` (`hirshfeld_weight`), `promolecule_density` (the molecular density is not loaded yet) | `atom_dict[n]['rho_weighted']` |
| 4 | `diffusion_factors/` | `total_weights` | `grid` (`cart_array`, `quadrature_weights`), `centers`, Bragg-Slater radii | `grid.weights`, `grid.becke_n_iter`, `atom_dict[n]['n_electrons']`, `promolecule_n_electrons` |
| 4 | `diffusion_factors/` | `form_factor_spherical` | `atom_dict` (`rho_weighted`, `center`), `grid`, `parameters/q_grid.py` | `q_grid`, `atom_dict[n]['form_factor']` |

Step 4 also integrates each isolated density and the promolecule density: `python main.py` prints these numbers of electrons, which should equal `Z` and the sum of `Z`. It then computes the spherical scattering factor f(|q|) of each Hirshfeld atom on the `|q|` values of `q_grid` (`Q_MAX`, `N_Q` in `parameters/q_grid.py`). Step 5 (Debye-Waller factors, structure factors) is not written yet.

Fields of `ProjectState` not yet filled by the pipeline: `molecular_density` (the file `multiwfn_data/urea_molecular_density.txt` exists and is checked by `verify_density_grid`, but `main.py` does not load it yet, so the Hirshfeld atoms are still built from the promolecule density) and `q_grid.vectors` (q vectors of the reflections (h, k, l), for step 5).

## The grid and the densities must match

The densities in `multiwfn_data/` are **not computed by this code**: Multiwfn evaluates them on a list of points that we give it. The k-th value of every density file corresponds to the k-th point of that list.

The grid generated in step 2 must therefore be **exactly the grid the densities were computed on**: same parameters, same atom order, same point order. If the grid changes (parameters, radial mapping, number of points), the density files must be regenerated:

1. generate the grid with `generate_grid`;
2. export it with `becke_grid.becke_grid.export_grid_for_multiwfn(grid, path)`;
3. compute with Multiwfn, on this file, the density of the promolecule, of each isolated atom, and of the molecule (protocol below);
4. replace the files in `multiwfn_data/` and check consistency with `python -m docs.agents.scripts.check_multiwfn_grid`.

### Multiwfn protocol

The steps below reproduce the exact isolated-atom and promolecule densities used in `multiwfn_data/` (all coordinates and densities are in atomic units):

1. **Working directory setup**:
   - Copy the `examples/atomwfn/` folder shipped with Multiwfn (`ROHF,UB3LYP_6-31Gx_6d` isolated-atom `.wfn` files) into an `atomwfn/` folder inside the working directory.
   - Copy `multiwfn_data/urea.txt` to `urea.wfn` (Multiwfn detects the `.wfn` format from the file extension).
2. **Promolecule density** (`multiwfn_data/urea_promolecule_density.txt`):
   - Open `urea.wfn` in Multiwfn and run `5` (grid calculation) → `-1` (promolecule property) → `1` (electron density) → `100` (load points from external file) → path to the exported grid file → output file path.
   - During step `-1`, Multiwfn uses `atomwfn/` and automatically writes one translated `.wfn` file per atom in `wfntmp/` (e.g. `wfntmp/C    1.wfn`, `wfntmp/O    2.wfn`, …, `wfntmp/H    8.wfn`).
3. **Isolated atomic densities** (`multiwfn_data/Isolated_Densities/*.txt`):
   - For each `wfntmp/<element> <atom_num>.wfn`, open it in Multiwfn and run `5` → `1` (electron density) → `100` → same grid file → output file path.
   - Replace the first line of each output file (which contains the number of points) with the atom header expected by `load_electronic_density` (e.g. `C  1`, `O  2`, `N  3`, …).
4. **Molecular electron density** (`rho_mol`, for Hirshfeld atomic densities):
   - Open `urea.wfn` in Multiwfn and run `5` → `1` (electron density) → `100` → same grid file → output file path.

## Folders

### `extract_parameters/`: reading Multiwfn files

| function | input | output |
|---|---|---|
| `extract_centers_atoms(file_path)` | Multiwfn description of the molecule (`urea.txt`) | `centers`: `(N_atoms, 3)` array, bohr; `atom_dict`: `{atom_num: {'element', 'Z', 'center'}}` |
| `load_electronic_density(filepath, atom_dict)` | density of one isolated atom, on the grid | `atom_dict`, with `'rho'`: `(N_points,)` added to the matching atom |
| `load_density_promolecule(filepath)` | promolecule density, on the grid | `(N_points,)` array |
| `verify_density_grid(filepath, grid, tol=1e-5)` | Multiwfn density file, `grid` (`(N_points, 3)` in bohr) | `None` (raises `ValueError` if length or coordinates differ beyond `tol`) |

Density files are text files: a header line (the atom, e.g. `C  1`, or the number of points), then one line per grid point: `x  y  z  value`. The `load_*` functions read only the last column; `verify_density_grid` checks the coordinates against the grid. The atom a file belongs to is read from its header, so file names and order do not matter.

### `becke_grid/`: the integration grid

Each atom gets its own spherical grid: radial points (Gauss-Chebyshev of the second kind, mapped to `[0, ∞[` with `r = r_m (1+x)/(1-x)`, `r_m` and the number of radial points chosen per element in `parameters/grid.py`) combined with Lebedev directions. The atomic grids are then stacked into the full grid.

| function | input | output |
|---|---|---|
| `generate_grid(atom_dict, r_m, n_radial, lebedev_order)` | `atom_dict` (`element`, `center`), `r_m` and number of radial points per element, Lebedev order | `cart_array`: `{atom_num: (n_radial * n_ang, 3)}`; `grid`: `(N_points, 3)`, bohr; `quadrature_weights`: `(N_points,)`, radial × angular weight of each point (`r²` included) |
| `lebedev(lebedev_order)` | Lebedev order | unit directions `(n_ang, 3)`, weights `(n_ang,)` summing to 4π |
| `gauss_chebyshev(n)` | number of points | `x_i` in `[-1, 1]` and weights `w_i` such that `∫ f dx ≈ Σ w_i f(x_i)` |
| `radial_grid(n_radial, r_m)` | number of radial points, `r_m` | radii `r_i` and weights such that `∫ g(r) r² dr ≈ Σ w_i g(r_i)` |
| `export_grid_for_multiwfn(grid, output_path)` | full grid | text file read by Multiwfn |

Point order: atoms in the order of `atom_dict`; inside an atom, shell by shell (index `k = i_radial * n_ang + j_angular`). `np.concatenate(list(cart_array.values()))` gives `grid`.

For urea with the parameters of `parameters/grid.py` (60 radial points, Lebedev order 53, i.e. 974 directions): 58 440 points per atom, 467 520 in total.

Other files: `lebedev_*.txt` (Lebedev directions and weights: φ, θ in degrees, weight; weights sum to 1), `urea_grid_multiwfn.txt` (grid exported for Multiwfn), `verif_lebedev.py`, `basis_functions.py`, `fonction_ri(P).py` (tests and explorations, not called by the pipeline).

Running `python -m becke_grid.becke_grid` (from the repository root) plots the grid of a water molecule.

### `hirshfeld_partitioning/`: Hirshfeld partition

The Hirshfeld weight of atom A at point r is the share of the promolecule density that comes from A:

```
w_A(r) = rho_A(r) / rho_promolecule(r)
```

where `rho_A` is the density of the isolated atom A. The weights sum to 1 at every point.

| function | input | output |
|---|---|---|
| `hirshfeld_weight(atom_dict, density_promolecule)` | `atom_dict` (`rho`), promolecule density | `atom_dict`, with `'hirshfeld_weight'`: `(N_points,)` added to each atom |
| `calcul_final_densities(atom_dict, electronic_density)` | `atom_dict` (`hirshfeld_weight`), molecular density | `atom_dict`, with `'rho_weighted'` added |
| `export_hirshfeld_weights(grid_coordinates, weights, filename, folder_name)` | grid, weights of one atom | text file `x y z w` |
| `plot_weight(grid, atom_dict)` | grid, `atom_dict` | interactive 3D plot of the weights of one atom (asks for the atom number) |

### `diffusion_factors/`: integration and scattering factors

`poids.py`: `becke_weights(points, centers, radii, n_iter)` gives the Becke partition weights `(N_atoms, N_points)` (Becke 1988, eq. 11-22 and appendix). `radii` are the Bragg-Slater radii of the atoms (only their ratios matter), `n_iter` the number of iterations of the Becke polynomial.

`calcul.py`: `total_weights(cart_array, quadrature_weights, centers, radii, n_iter)` multiplies the quadrature weights of `generate_grid` by the Becke weight of the atom each point belongs to. `main.py` stores the result in `state.grid.weights`. Any integral over the molecule then becomes a sum over the grid points:

```python
integral = np.sum(state.grid.weights * values)   # values: (N_points,) array
```

`form_factor(rho_j, center_j, grid, w_tot, q_vectors)` gives the complex f_j(q) for q vectors `(K, 3)`; `form_factor_spherical(rho_j, center_j, points, weights, q_norms)` gives its average over the directions of q, f(|q|) = Σ_k W_k ρ_j(r_k) sin(q d_k)/(q d_k) with d_k = |r_k − R_j|.

### `residual_densities/`: structure factors and residual densities

Standalone scripts, not called by `main.py`. They compare experimental and theoretical structure factors and plot the residual density.

| script | reads | produces |
|---|---|---|
| `Importation facteur de structure expérimentaux.py` | `FS expérimentaux.hkl` | `FS_expérimentaux_dict.py`: squared modulus of the experimental structure factors and their standard deviation, indexed by (h, k, l) |
| `Importation facteur de structure théorique et phases.py` | `FS Théorique + Phase.out` (CRYSTAL14 output) | `FS_théorique_dynamique_dict.py`, `FS_théorique_statique_dict.py`: real part, imaginary part and phase of the theoretical structure factors |
| `Calcul 3D Grid.py` | the dictionaries above | `delta_rho_flat.npz`: residual density on a 3D grid (Fourier transform) |
| `Plot 3D.py` | `delta_rho_flat.npz` | interactive 3D map; display saturated at 10 e⁻/Å³ |
| `Calcul 2D + Plot.py` | the dictionaries above | 2D residual density in a chosen plane, for molecule A or B, with the position of the molecule in the unit cell |

### Data folders

| folder | content |
|---|---|
| `multiwfn_data/urea.txt` | geometry and atoms of urea, from Multiwfn |
| `multiwfn_data/Isolated_Densities/` | density of each isolated atom, on the grid (one file per atom) |
| `multiwfn_data/urea_promolecule_density.txt` | promolecule density, on the grid |
| `multiwfn_data/urea_molecular_density.txt` | molecular electron density $\rho_{\text{mol}}$, on the grid |
| `multiwfn_data/Weights_Urea_Grid/` | Hirshfeld weights exported (`x y z w`) on the **old** grid (148 048 points); outdated, not read by the pipeline |
| `multiwfn_data/Weights_Urea_BI/` | Hirshfeld weights as cube files (`.cub`), for visualization |
| `experimental_data/` | experimental structure factors (`.hkl`), theoretical structure factors and phases (`.out`), crystal structure (`urea_pack.cif`) |

## Tests

`uv run pytest`. The fixture in `conftest.py` runs `main.py` and exposes `state.atom_dict` to the tests.

| file | checks |
|---|---|
| `tests/test_partitioning.py` | all `rho` arrays have the same length; Hirshfeld weights sum to 1 wherever the density is not negligible |
| `diffusion_factors/test_poids.py` | 7 checks on Chebyshev, radial, Lebedev, Becke, and total integration weights |
| `diffusion_factors/test_calcul.py` | 7 checks on `form_factor`: analytical Fourier transforms up to $q = 9.6\text{ bohr}^{-1}$, Friedel symmetry, phase shift, isolated-atom isotropy/reality, Waasmaier-Kirfel comparison, Hirshfeld asphericity/$C_{2v}$ symmetry, and molecular reconstruction |
