#!/usr/bin/env python3
"""Run the controlled five-species electronic-spectrum study.

Run from any directory after building develop in ROOT/build.
Only the standard Python library is needed.
A fresh output directory is required; all inputs, logs and CSVs are retained.
"""
import argparse
import csv
import hashlib
import json
import math
import shutil
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPECIES = ("N", "O", "N2", "O2", "NO")
TEMPS = tuple(range(300, 8001, 50))
PRESSURES = {"1atm": 101325.0, "0p001atm": 101.325}
CASES = {
    "M2": {},
    "M0": {"N": 1, "O": 1, "O2": 1, "NO": 1},
    "M1": {"N": 1, "O": 3, "O2": 1, "NO": 1},
    "N_only": {"N": 1},
    "O_lowest_only": {"O": 1},
    "O_ground_term_only": {"O": 3},
    "O2_only": {"O2": 1},
    "NO_only": {"NO": 1},
}
# Match include/core/constants.hpp in the current solver.
KB, H, C = 1.38064852e-23, 6.6261e-34, 2.99792458e8
RESIDUAL_TOL = 1e-10
CHECK_TOL = 1e-8
TRACE_THRESHOLD = 1e-4
COMPOSITION_THRESHOLD = 0.01


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_rows(path):
    with path.open(newline="") as stream:
        raw = list(csv.DictReader(stream))
    rows = {float(row["T"]): row for row in raw}
    if len(raw) != len(TEMPS) or set(rows) != set(TEMPS):
        raise ValueError(f"Invalid temperature grid: {path}")
    return rows


def write_rows(path, rows):
    if not rows:
        raise ValueError(f"No data for {path}")
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def config(pressure, case):
    return {
        "components": list(SPECIES),
        "temperature": "300:8000:50",
        "pressure": pressure,
        "initial_mole_fractions": [0, 0, 0.8, 0.2, 0],
        "electronic_levels": CASES[case],
        "vibrational_anharmonicity_cm1": {"N2": 14.1351},
        "max_iter": 1000,
        "residual_tolerance": RESIDUAL_TOL,
        "step_tolerance": 1e-13,
    }


def check_run(stem, pressure):
    fractions = read_rows(stem.with_suffix(".csv"))
    diagnostics = read_rows(stem.with_suffix(".diagnostics.csv"))
    rows = {}
    for T in TEMPS:
        d = diagnostics[T]
        x = {s: float(fractions[T][s]) for s in SPECIES}
        z = {s: float(d["lnZ_" + s]) for s in SPECIES}
        residual = float(d["normalized_residual"])
        iterations = int(d["iterations"])
        if (d["success"] != "1" or not math.isfinite(residual)
                or not 0 <= residual <= RESIDUAL_TOL
                or not 0 <= iterations <= 1000
                or any(not math.isfinite(v) or not 0 < v <= 1 for v in x.values())
                or any(not math.isfinite(v) for v in z.values())):
            raise ValueError(f"Invalid or unconverged result: {stem}, T={T}")
        norm = abs(math.fsum(x.values()) - 1)
        n_atoms = x["N"] + 2*x["N2"] + x["NO"]
        o_atoms = x["O"] + 2*x["O2"] + x["NO"]
        balance = abs(n_atoms/(n_atoms + o_atoms) - 0.8)
        ln_np = math.log(pressure/(KB*T))
        mu = {s: math.log(x[s]) + ln_np - z[s] for s in SPECIES}
        defect = max(abs(2*mu["N"] - mu["N2"]),
                     abs(2*mu["O"] - mu["O2"]),
                     abs(mu["N"] + mu["O"] - mu["NO"]))
        if max(norm, balance, defect) > CHECK_TOL:
            raise ValueError(f"Balance or equilibrium check failed: {stem}, T={T}")
        rows[T] = dict(x=x, z=z, residual=residual, iterations=iterations,
                       normalization=norm, atom_balance=balance, defect=defect)
    return rows


def expected_delta_lnZ(data, species, T, case):
    count = CASES[case].get(species)
    if count is None:
        return 0.0
    levels = sorted(data[species]["energy_levels"], key=lambda row: row["T_i"])
    weights = [level["p_i"] * math.exp(-H*C*100*level["T_i"]/(KB*T))
               for level in levels]
    return math.log(math.fsum(weights[:count])/math.fsum(weights))


def grid_intervals(temps):
    """Report contiguous sampled points, not interpolated crossings."""
    ranges = []
    for T in temps:
        if ranges and T == ranges[-1][1] + 50:
            ranges[-1][1] = T
        else:
            ranges.append([T, T])
    return ";".join(str(a) if a == b else f"{a}-{b}" for a, b in ranges)


def analyse(out, data):
    curves, summary, species_summary = [], [], []
    for label, p in PRESSURES.items():
        runs = {case: check_run(out / label / case, p) for case in CASES}
        ref = runs["M2"]
        for case, rows in runs.items():
            ec, deltas, rels = {}, {s: {} for s in SPECIES}, {s: {} for s in SPECIES}
            max_z_defect = 0.0
            for T in TEMPS:
                row, base = rows[T], ref[T]
                dz = {s: row["z"][s] - base["z"][s] for s in SPECIES}
                z_defect = max(abs(dz[s] - expected_delta_lnZ(data, s, T, case))
                               for s in SPECIES)
                if z_defect > CHECK_TOL:
                    raise ValueError(f"Unintended partition function change: {label}/{case}, T={T}")
                max_z_defect = max(max_z_defect, z_defect)
                delta = {s: row["x"][s] - base["x"][s] for s in SPECIES}
                rel = {s: delta[s]/base["x"][s] if base["x"][s] >= TRACE_THRESHOLD else None
                       for s in SPECIES}
                ec[T] = 0.5*math.fsum(abs(v) for v in delta.values())
                for s in SPECIES:
                    deltas[s][T] = delta[s]
                    if rel[s] is not None:
                        rels[s][T] = rel[s]
                record = dict(pressure_Pa=p, pressure_case=label, model=case, T=T,
                              E_chi=ec[T], residual=row["residual"],
                              iterations=row["iterations"], atom_balance=row["atom_balance"],
                              equilibrium_defect=row["defect"])
                for s in SPECIES:
                    record.update({f"chi_{s}": row["x"][s], f"delta_chi_{s}": delta[s],
                                   f"relative_delta_{s}": rel[s], f"delta_lnZ_{s}": dz[s]})
                curves.append(record)
            peak_T = max(ec, key=ec.get)
            summary.append(dict(pressure_Pa=p, pressure_case=label, model=case,
                                points=len(rows), max_E_chi=ec[peak_T], peak_T_K=peak_T,
                                E_chi_gt_0p01_grid=grid_intervals(
                                    [t for t in TEMPS if ec[t] > COMPOSITION_THRESHOLD]),
                                max_residual=max(r["residual"] for r in rows.values()),
                                max_iterations=max(r["iterations"] for r in rows.values()),
                                max_normalization=max(r["normalization"] for r in rows.values()),
                                max_atom_balance=max(r["atom_balance"] for r in rows.values()),
                                max_equilibrium_defect=max(r["defect"] for r in rows.values()),
                                max_delta_lnZ_defect=max_z_defect))
            for s in SPECIES:
                t_abs = max(deltas[s], key=lambda t: abs(deltas[s][t]))
                t_rel = max(rels[s], key=lambda t: abs(rels[s][t])) if rels[s] else None
                species_summary.append(dict(pressure_Pa=p, pressure_case=label, model=case,
                                            species=s, signed_delta_at_abs_peak=deltas[s][t_abs],
                                            abs_peak_T_K=t_abs,
                                            signed_relative_at_peak=rels[s].get(t_rel),
                                            relative_peak_T_K=t_rel,
                                            reference_chi_min_for_relative=TRACE_THRESHOLD))
            print(f"{label:9s} {case:20s}: max E_chi={100*ec[peak_T]:.6g}% at {peak_T} K")
    write_rows(out / "curves.csv", curves)
    write_rows(out / "summary.csv", summary)
    write_rows(out / "species_summary.csv", species_summary)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "build" / "air_study",
                        help="new directory for inputs and results")
    args = parser.parse_args()
    out = args.output.resolve()
    build = ROOT / "build"
    exe = build / "ryad-solver"
    database = ROOT / "data" / "molecules.json"
    if not exe.is_file():
        parser.error(f"Build the solver first: {exe}")
    out.mkdir(parents=True, exist_ok=False)
    shutil.copyfile(database, out / "molecules.json")
    data = json.loads((out / "molecules.json").read_text())
    git = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True)
    metadata = dict(git_head=git.stdout.strip() if git.returncode == 0 else None,
                    executable_sha256=sha256(exe), database_sha256=sha256(database),
                    pressures_Pa=PRESSURES, cases=CASES,
                    temperature_K=[TEMPS[0], TEMPS[-1], 50],
                    composition_threshold=COMPOSITION_THRESHOLD,
                    relative_trace_threshold=TRACE_THRESHOLD)
    (out / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    failures = []
    for label, p in PRESSURES.items():
        folder = out / label
        folder.mkdir()
        for case in CASES:
            stem = folder / case
            path = stem.with_suffix(".json")
            path.write_text(json.dumps(config(p, case), indent=2) + "\n")
            with stem.with_suffix(".log").open("w") as log:
                result = subprocess.run([str(exe), str(path)], cwd=build, stdout=log,
                                        stderr=subprocess.STDOUT)
            print(f"{label}/{case}: exit {result.returncode}", flush=True)
            if result.returncode:
                failures.append(str(stem))
    if failures:
        raise SystemExit("Failed runs (see .log and diagnostics): " + ", ".join(failures))
    if sha256(database) != metadata["database_sha256"] or sha256(exe) != metadata["executable_sha256"]:
        raise SystemExit("Executable or database changed during the study")
    analyse(out, data)
    print(f"Results: {out}")


if __name__ == "__main__":
    main()
