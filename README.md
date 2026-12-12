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

The experiments use neutral gas mixtures. See [the data audit](docs/air-thermo-audit.md)
for the corrected constants and remaining limitations.

## Main five-species air study

After building the current develop branch in `build/`, run from the repository root:

```bash
python3 scripts/run_air_study.py
```

The script generates 16 configurations and runs 155 temperatures per
configuration (300–8000 K, step 50 K), at 101325 and 101.325 Pa.
All runs use the same N2 anharmonic correction (14.1351 cm^-1);
the existing O2 anharmonic and NO harmonic models are unchanged.
Only the number of retained electronic levels varies between models.

Outputs are stored in a fresh directory, by default `build/air_study/`.
To repeat a study without overwriting earlier data, use
`--output build/air_study_2`. No additional Python packages are needed.

- `summary.csv`: maximum composition deviation, sampled intervals above
  E_chi = 0.01, and numerical verification metrics.
- `species_summary.csv`: signed species deviations at the absolute and
  relative peaks. Relative deviations are evaluated only for reference
  mole fractions >= 1e-4.
- `curves.csv`: temperature-resolved fractions, differences and lnZ changes.
- Pressure-specific folders: every input, raw composition/diagnostic CSV,
  and solver log.
- `metadata.json` and `molecules.json`: run settings, binary/database
  fingerprints and the actual database snapshot. The git HEAD is recorded
  but does not independently prove the executable was built from that commit.

The analysis checks convergence, normalization, the nitrogen atom fraction,
three independent equilibrium identities and the expected changes in lnZ
from electronic truncation. No aggregate comparison is written if a run fails.
All error thresholds and maximum locations refer to the discrete grid.
M2 is a reference within the available finite spectra, not an exact model.
Ionization is excluded; the low-pressure, high-temperature results should
not be interpreted as validated physical air compositions.
