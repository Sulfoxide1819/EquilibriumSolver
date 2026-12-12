#!/usr/bin/env python3
"""Check binary equilibrium CSVs against the exact two-species solution.
Uses only the Python standard library. Run after all five solver runs.
The analytic check uses the solver's exported lnZ; it tests equilibrium,
not the accuracy of the partition functions themselves.
"""
import argparse
import csv
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DIR = ROOT / "samples" / "binary"
# Same Boltzmann constant as include/core/constants.hpp.
KB = 1.38064852e-23
P_STD = 100000.0  # JANAF fourth edition, 1 bar
# Selected log10(K_f) for formation of one mole of atomic gas from A2(ref).
# N: https://janaf.nist.gov/tables/N-002.html
# O: https://janaf.nist.gov/tables/O-001.html
# Molecular reference tables: N-023.html and O-029.html.
JANAF = {
    "N": {1500: -13.217, 2000: -9.045, 2500: -6.535,
          3000: -4.857, 3500: -3.655, 4000: -2.751,
          4500: -2.046, 5000: -1.480, 5500: -1.015, 6000: -0.625},
    "O": {1500: -5.392, 2000: -3.175, 2500: -1.839,
          3000: -0.946, 3500: -0.307, 4000: 0.173,
          4500: 0.547, 5000: 0.846, 5500: 1.092, 6000: 1.296},
}

def read_rows(path):
    with path.open(newline="") as f:
        rows = list(csv.DictReader(f))
    keyed = {float(row["T"]): row for row in rows}
    if not rows or len(keyed) != len(rows):
        raise ValueError(f"Empty or duplicate temperature rows: {path}")
    return keyed

def atom_fraction(log_kappa):
    return 2.0 / (1.0 + math.hypot(1.0, 2.0 * math.exp(-0.5 * log_kappa)))

def check(atom, model):
    stem = DIR / f"{atom}_{model}"
    cfg = json.loads(stem.with_suffix(".json").read_text())
    pressure = cfg["pressure"]
    tol = cfg.get("residual_tolerance", 1e-10)
    molecule = atom + "2"
    rows = read_rows(stem.with_suffix(".csv"))
    diag = read_rows(stem.with_suffix(".diagnostics.csv"))
    start, stop, step = map(int, cfg["temperature"].split(":"))
    if rows.keys() != diag.keys() or set(rows) != set(range(start, stop + 1, step)):
        raise ValueError(f"Temperature mismatch: {stem}")
    values = {}
    worst_abs = worst_log = worst_norm = 0.0
    janaf_errors = []
    for T in sorted(rows):
        r, d = rows[T], diag[T]
        x, y = float(r[atom]), float(r[molecule])
        residual = float(d["normalized_residual"])
        la, lm = float(d["lnZ_" + atom]), float(d["lnZ_" + molecule])
        if (d["success"] != "1" or not all(map(math.isfinite, (x, y, residual, la, lm)))
                or residual < 0 or residual > tol or x <= 0 or y <= 0):
            raise ValueError(f"Invalid or unconverged point: {stem}, T={T}")
        lk = 2 * la - lm + math.log(KB * T / pressure)
        log_kp = lk + math.log(pressure / P_STD)
        exact = atom_fraction(lk)
        err = abs(x - exact)
        logerr = abs(2 * math.log(x) - math.log(y) - lk)
        normerr = abs(x + y - 1)
        worst_abs = max(worst_abs, err)
        worst_log = max(worst_log, logerr)
        worst_norm = max(worst_norm, normerr)
        if max(err, normerr, logerr) > 1e-8:
            raise ValueError(f"Analytic check failed: {stem}, T={T}")
        if T in JANAF[atom]:
            # log10(Kp,diss) = 2 log10(Kf,atom), because Kf,A2(ref) = 1.
            log_kp_janaf = 2 * math.log(10) * JANAF[atom][T]
            janaf_errors.append((abs(math.expm1(log_kp - log_kp_janaf)), T))
        values[T] = x
    print(f"{atom} {model}: {len(values)} points; max |dx|={worst_abs:.3e}, "
          f"log equilibrium defect={worst_log:.3e}, normalization={worst_norm:.3e}")
    if janaf_errors:
        error, T = max(janaf_errors)
        print(f"  JANAF Kp: max relative difference at sampled temperatures "
              f"= {100*error:.4g}% (T={T:g} K); "
              f"mean = {100*sum(e for e, _ in janaf_errors)/len(janaf_errors):.4g}%")
    return values

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--anharmonic", action="store_true",
                        help="also check the two N2 anharmonic runs")
    args = parser.parse_args()
    for atom, models in (("N", ["ground_levels"]), ("O", ["ground_levels", "ground_terms"])):
        reference = check(atom, "reference")
        for model in models:
            reduced = check(atom, model)
            error, T = max((abs(reduced[t]-reference[t]), t) for t in reference)
            print(f"  {model} vs reference: max E_chi={100*error:.6g}% at {T:g} K")

    if args.anharmonic:
        for model in ("reference", "ground_levels"):
            harmonic = check("N", model)
            anharmonic = check("N", model + "_anharmonic")
            delta, T = max((abs(anharmonic[t] - harmonic[t]), t) for t in harmonic)
            print(f"  N2 anharmonic vs harmonic ({model}): "
                  f"max E_chi={100*delta:.6g}% at {T:g} K")

if __name__ == "__main__":
    main()
