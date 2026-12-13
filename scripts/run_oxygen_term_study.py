#!/usr/bin/env python3
"""Controlled oxygen ground-term grouping experiment for article v0.4.

Uses the unchanged solver executable. Each variant has its own private
working directory and molecules.json; the repository database is untouched.
Run after building develop: python3 scripts/run_oxygen_term_study.py
"""
import argparse
import copy
import json
import math
import shutil
import subprocess
from pathlib import Path

from run_air_study import (
    ROOT, SPECIES, TEMPS, PRESSURES, KB, H, C, CHECK_TOL,
    TRACE_THRESHOLD, check_run, config, grid_intervals, sha256, write_rows,
)

MODELS = ("M2", "G5", "G9_0", "G9_avg")
GROUND = [(0.0, 5), (158.265, 3), (226.977, 1)]


def variants(data):
    levels = sorted(data["O"]["energy_levels"], key=lambda row: row["T_i"])
    if [(float(x["T_i"]), x["p_i"]) for x in levels[:3]] != GROUND:
        raise ValueError("Unexpected O ground-term levels; check database version")
    if len(levels) != 5 or [(float(x["T_i"]), x["p_i"]) for x in levels[3:]] != [
        (15867.862, 5), (33792.583, 1)
    ]:
        raise ValueError("Unexpected O excited terms; check database version")
    weight = sum(g for _, g in GROUND)
    mean = sum(e*g for e, g in GROUND)/weight
    replacements = {
        "G5": [copy.deepcopy(levels[0])],
        "G9_0": [{"state": "^3P_grouped_zero", "T_i": 0.0, "p_i": weight}],
        "G9_avg": [{"state": "^3P_grouped_centroid", "T_i": mean, "p_i": weight}],
    }
    result = {"M2": copy.deepcopy(data)}
    for name, ground in replacements.items():
        variant = copy.deepcopy(data)
        variant["O"]["energy_levels"] = ground + copy.deepcopy(levels[3:])
        result[name] = variant
    return result


def q_el(data, T):
    return math.fsum(
        row["p_i"]*math.exp(-H*C*100*row["T_i"]/(KB*T))
        for row in data["O"]["energy_levels"]
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path,
                        default=ROOT/"build"/"oxygen_term_study")
    parser.add_argument("--prepare-only", action="store_true",
                        help="write all eight configs and isolated databases, but do not run")
    args = parser.parse_args()
    out = args.output.resolve()
    exe = (ROOT/"build"/"ryad-solver").resolve()
    database = ROOT/"data"/"molecules.json"
    if not args.prepare_only and not exe.is_file():
        parser.error(f"Build the solver first: {exe}")
    source_sha = sha256(database)
    data = json.loads(database.read_text())
    cases = variants(data)
    out.mkdir(parents=True, exist_ok=False)
    workdirs = {}
    database_hashes = {}
    for model, variant in cases.items():
        work = out/"models"/model/"build"
        work.mkdir(parents=True)
        target = work.parent/"data"/"molecules.json"
        target.parent.mkdir()
        if model == "M2":
            shutil.copyfile(database, target)
        else:
            target.write_text(json.dumps(variant, indent=2)+"\n")
        workdirs[model] = work
        database_hashes[model] = sha256(target)
    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT,
                          capture_output=True, text=True)
    metadata = dict(
        git_head=head.stdout.strip() if head.returncode == 0 else None,
        executable_sha256=sha256(exe) if exe.is_file() else None,
        source_database_sha256=source_sha,
        variant_database_sha256=database_hashes,
        pressure_Pa=PRESSURES, temperature_K=[300,8000,50],
        electronic_levels_O={k:v["O"]["energy_levels"] for k,v in cases.items()},
        note="Higher O terms and all other species are unchanged. "
             "The centroid uses the original energy zero."
    )
    (out/"metadata.json").write_text(json.dumps(metadata, indent=2)+"\n")
    for label, p in PRESSURES.items():
        folder = out/label
        folder.mkdir()
        for model in MODELS:
            # Empty electronic_levels: use every record in the variant database.
            path = folder/(model+".json")
            path.write_text(json.dumps(config(p, "M2"), indent=2)+"\n")
    if args.prepare_only:
        print(f"Prepared configurations and databases: {out}")
        return

    failures = []
    for label, p in PRESSURES.items():
        for model in MODELS:
            path = out/label/(model+".json")
            with path.with_suffix(".log").open("w") as log:
                run = subprocess.run([str(exe), str(path)], cwd=workdirs[model],
                                     stdout=log, stderr=subprocess.STDOUT)
            print(f"{label}/{model}: exit {run.returncode}", flush=True)
            if run.returncode:
                failures.append(str(path))
    if failures:
        raise SystemExit("Failed runs (see logs): "+", ".join(failures))
    if sha256(database) != source_sha or sha256(exe) != metadata["executable_sha256"]:
        raise SystemExit("Source database or executable changed during experiment")
    for model, work in workdirs.items():
        if sha256(work.parent/"data"/"molecules.json") != database_hashes[model]:
            raise SystemExit("Variant database changed during experiment: "+model)

    curves, summary = [], []
    for label, p in PRESSURES.items():
        ref = check_run(out/label/"M2", p)
        for model in MODELS:
            rows = ref if model == "M2" else check_run(out/label/model, p)
            errors = {}
            max_z_defect = 0.0
            for T in TEMPS:
                row, base = rows[T], ref[T]
                dz = {s:row["z"][s]-base["z"][s] for s in SPECIES}
                expected = math.log(q_el(cases[model], T)/q_el(data, T))
                defect = max(abs(dz[s]-(expected if s=="O" else 0.0))
                             for s in SPECIES)
                if defect > CHECK_TOL:
                    raise ValueError(f"Unexpected lnZ change: {label}/{model}, T={T}")
                max_z_defect = max(max_z_defect, defect)
                delta = {s:row["x"][s]-base["x"][s] for s in SPECIES}
                errors[T] = 0.5*math.fsum(abs(v) for v in delta.values())
                record = dict(pressure_Pa=p, pressure_case=label, model=model,
                              T=T, E_chi=errors[T], delta_lnZ_O=dz["O"],
                              expected_delta_lnZ_O=expected,
                              residual=row["residual"], iterations=row["iterations"],
                              atom_balance=row["atom_balance"],
                              equilibrium_defect=row["defect"])
                for s in SPECIES:
                    record["chi_"+s] = row["x"][s]
                    record["delta_chi_"+s] = delta[s]
                    record["relative_delta_"+s] = (
                        delta[s]/base["x"][s] if base["x"][s] >= TRACE_THRESHOLD else None
                    )
                curves.append(record)
            peak = max(errors, key=errors.get)
            summary.append(dict(
                pressure_Pa=p, pressure_case=label, model=model,
                points=len(rows), max_E_chi=errors[peak], peak_T_K=peak,
                E_chi_gt_0p01_grid=grid_intervals([t for t in TEMPS if errors[t] > 0.01]),
                max_residual=max(r["residual"] for r in rows.values()),
                max_atom_balance=max(r["atom_balance"] for r in rows.values()),
                max_equilibrium_defect=max(r["defect"] for r in rows.values()),
                max_delta_lnZ_defect=max_z_defect))
            print(f"{label:9s} {model:8s}: max E_chi={100*errors[peak]:.6g}% at {peak} K")
    write_rows(out/"curves.csv", curves)
    write_rows(out/"summary.csv", summary)
    print(f"Results: {out}")


if __name__ == "__main__":
    main()
