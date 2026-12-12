# EquilibriumSolver
## Install dependencies
```bash
sudo apt install libeigen3-dev nlohmann-json3-dev
```
## Build
```bash
cd <source_directory>
mkdir build
cd build
cmake ..
make
```
## Run
```bash
./ryad-solver ../samples/CO_mixture.json
```

## Electronic-spectrum experiments (develop)

Run from the build directory (the solver reads ../data/molecules.json).
An optional `electronic_levels` object maps species names to the number
of lowest-energy tabulated levels to keep. Missing keys retain the entire
available spectrum. A species without tabulated levels cannot be truncated.
Example: `"electronic_levels": {"N": 1, "O": 3, "O2": 1}`.
The full available spectrum is a reference model, not an exact spectrum.

Optional solver parameters (defaults):
`max_iter = 1000`, `residual_tolerance = 1e-10` (dimensionless),
`step_tolerance = 1e-13` (stagnation threshold).

Every run writes a composition CSV and a companion .diagnostics.csv
next to its input JSON. Exit status 2 indicates at least one failed
temperature point; do not use failed rows in comparisons.

The first smoke test uses only neutral gas mixtures. Spectroscopic values
have not yet been audited or changed in this branch.
