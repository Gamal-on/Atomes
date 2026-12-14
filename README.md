# ATOMES

Reconstruction of the structure factor of urea from atomic contributions.

The electron density of the molecule is split between its atoms with the **Hirshfeld partition**, on a multicenter **Becke grid** (Becke, *J. Chem. Phys.* 88, 2547, 1988). The atomic densities are then used to compute atomic scattering factors, which are compared with experimental structure factors through residual density maps.

Electron densities are computed with [Multiwfn](http://sobereva.com/multiwfn/). This repository does not call Multiwfn: the files it produced are stored in `multiwfn_data/`.

## Quick start

Requirements: [uv](https://docs.astral.sh/uv/getting-started/installation/).

```bash
git clone git@github.com:Gamal-on/Atomes.git
cd Atomes
uv sync                     # create the environment from uv.lock
uv run python main.py       # run the pipeline
```

Development commands (with [just](https://github.com/casey/just)):

| command | effect |
|---|---|
| `just install` | `uv sync` |
| `just lint` | lint and fix with ruff |
| `just ty` | type check |
| `just precommit` | lint + type check, run before pushing |
| `uv run pytest` | run the tests |

## Project layout

```
main.py                   pipeline: runs every step and fills the shared state
state.py                  shared state: every object computed by the pipeline (shapes, units)
parameters/               physical constants and parameters to choose (grid)
extract_parameters/       read the files produced by Multiwfn
becke_grid/               multicenter integration grid (Gauss-Chebyshev x Lebedev)
hirshfeld_partitioning/   Hirshfeld weights and atomic densities
diffusion_factors/        integration weights and atomic scattering factors (work in progress)
residual_densities/       standalone scripts: structure factors and residual density maps
multiwfn_data/            input data computed with Multiwfn (geometry, densities)
experimental_data/        experimental and theoretical structure factors, crystal structure
tests/                    pytest tests
```

## Documentation

- [Architecture](docs/architecture.md): the pipeline step by step, what each folder reads and writes in the shared state, units and conventions.
- Function-level details (arguments, shapes, units) are in the docstrings of each function.

## License

See [LICENSE](LICENSE).
