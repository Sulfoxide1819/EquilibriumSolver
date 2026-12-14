#!/usr/bin/env python3
"""Compare deletion and centroid grouping of N and O2 electronic states.

Run from repository root after building develop:
    python3 scripts/run_spectrum_grouping_study.py
Use --prepare-only to generate inputs and isolated databases without running.
The repository database and solver executable are never modified.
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

# Each group is (indices in energy-sorted original spectrum, operation).
# drop removes the group; centroid preserves sum(g) and sum(g*E).
# All unlisted levels and all other species are retained unchanged.
EXPECTED = {
    "N": [(0.,4),(19224.464,6),(19233.177,4),(28838.92,2),(28839.306,4)],
    "O2": [(0.,3),(7917.54,2),(13195.07,1),(33055.71,1),
           (34690.91,6),(35393.08,3),(49792.11,3)],
}
CASES = {
    "M2": (None, []),
    "N_ground": ("N", [([1,2,3,4],"drop")]),
    "N_term_centroids": ("N", [([1,2],"centroid"),([3,4],"centroid")]),
    "N_excited_centroid": ("N", [([1,2,3,4],"centroid")]),
    "O2_ground": ("O2", [([1,2,3,4,5,6],"drop")]),
    "O2_first3": ("O2", [([3,4,5,6],"drop")]),
    "O2_low_pair_removed": ("O2", [([1,2],"drop")]),
    "O2_low_pair_centroid": ("O2", [([1,2],"centroid")]),
    "O2_excited_centroid": ("O2", [([1,2,3,4,5,6],"centroid")]),
}
C2 = 100*H*C/KB


def sorted_levels(data, species):
    return sorted(data[species]["energy_levels"], key=lambda row: row["T_i"])


def group_stats(levels):
    g = sum(x["p_i"] for x in levels)
    mean = math.fsum(x["p_i"]*x["T_i"] for x in levels)/g
    var = math.fsum(x["p_i"]*(x["T_i"]-mean)**2 for x in levels)/g
    return g, mean, math.sqrt(var)


def variants(data):
    for species, expected in EXPECTED.items():
        actual = [(float(x["T_i"]), x["p_i"]) for x in sorted_levels(data, species)]
        if actual != expected:
            raise ValueError(f"Unexpected spectrum for {species}; check database version")
    result, descriptors = {}, {}
    for model, (species, operations) in CASES.items():
        variant = copy.deepcopy(data)
        descriptors[model] = []
        if species is not None:
            levels = sorted_levels(data, species)
            used, replacement = set(), []
            for indices, op in operations:
                if used.intersection(indices) or 0 in indices:
                    raise ValueError(f"Overlapping groups or altered ground state: {model}")
                used.update(indices)
                group = [levels[i] for i in indices]
                g, mean, sigma = group_stats(group)
                descriptors[model].append(dict(
                    indices=indices, operation=op, levels=group,
                    weight=g, centroid_cm1=mean, sigma_cm1=sigma))
                if op == "centroid":
                    replacement.append(dict(state="effective_"+model+"_"+str(indices[0]),
                                            T_i=mean,p_i=g))
                elif op != "drop":
                    raise ValueError(f"Unknown operation: {op}")
            kept = [x for i,x in enumerate(levels) if i not in used]
            variant[species]["energy_levels"] = sorted(kept+replacement,
                                                       key=lambda x:x["T_i"])
            # Confirm that no other data were accidentally altered.
            restored = copy.deepcopy(variant)
            restored[species]["energy_levels"] = copy.deepcopy(data[species]["energy_levels"])
            if restored != data:
                raise ValueError(f"Unintended database modification: {model}")
        result[model] = variant
    return result, descriptors


def q_levels(levels, T):
    return math.fsum(x["p_i"]*math.exp(-C2*x["T_i"]/T) for x in levels)


def q_el(data, species, T):
    return q_levels(data[species]["energy_levels"],T)


def analyse(out, data, cases, descriptors):
    curves, summary, group_curves = [], [], []
    for model,(species,_) in CASES.items():
        if species is None:
            continue
        for j,g in enumerate(descriptors[model],1):
            for T in TEMPS:
                qg = q_levels(g["levels"],T)
                q = q_el(data,species,T)
                qapp = (g["weight"]*math.exp(-C2*g["centroid_cm1"]/T)
                        if g["operation"] == "centroid" else 0.0)
                eta = C2*g["sigma_cm1"]/T
                spread = C2*(max(x["T_i"] for x in g["levels"])
                             -min(x["T_i"] for x in g["levels"]))/T
                group_curves.append(dict(
                    model=model,species=species,group=j,T=T,operation=g["operation"],
                    weight=g["weight"],centroid_cm1=g["centroid_cm1"],
                    sigma_cm1=g["sigma_cm1"],eta=eta,span_over_kT=spread,
                    reference_group_share=qg/q,group_relative_loss=1-qapp/qg,
                    contribution_to_total_relative_loss=(qg-qapp)/q,
                    leading_group_loss_eta2_over2=eta**2/2 if g["operation"]=="centroid" else None))
    write_rows(out/"group_curves.csv",group_curves)
    for label,p in PRESSURES.items():
        ref = check_run(out/label/"M2",p)
        for model,(species,_) in CASES.items():
            rows = ref if model=="M2" else check_run(out/label/model,p)
            errors, log_changes = {}, {}
            max_z_defect = 0.0
            for T in TEMPS:
                row,base = rows[T],ref[T]
                dz = {s:row["z"][s]-base["z"][s] for s in SPECIES}
                expected = (math.log(q_el(cases[model],species,T)/q_el(data,species,T))
                            if species else 0.0)
                defect = max(abs(dz[s]-(expected if s==species else 0.0)) for s in SPECIES)
                if defect > CHECK_TOL:
                    raise ValueError(f"Unexpected lnZ change: {label}/{model}, T={T}")
                max_z_defect = max(max_z_defect,defect)
                delta = {s:row["x"][s]-base["x"][s] for s in SPECIES}
                errors[T] = 0.5*math.fsum(abs(v) for v in delta.values())
                log_changes[T] = expected
                record = dict(pressure_Pa=p,pressure_case=label,model=model,
                              changed_species=species or "",T=T,E_chi=errors[T],
                              delta_lnZ_changed=dz[species] if species else 0.,
                              expected_delta_lnZ=expected,
                              residual=row["residual"],iterations=row["iterations"],
                              atom_balance=row["atom_balance"],equilibrium_defect=row["defect"])
                for s in SPECIES:
                    record["chi_"+s] = row["x"][s]
                    record["delta_chi_"+s] = delta[s]
                    record["relative_delta_"+s] = (delta[s]/base["x"][s]
                        if base["x"][s]>=TRACE_THRESHOLD else None)
                    record["delta_lnZ_"+s] = dz[s]
                curves.append(record)
            peak = max(errors,key=errors.get)
            summary.append(dict(
                pressure_Pa=p,pressure_case=label,model=model,changed_species=species or "",
                points=len(rows),max_E_chi=errors[peak],peak_T_K=peak,
                delta_lnZ_at_peak=log_changes[peak],
                max_abs_delta_lnZ=max(abs(v) for v in log_changes.values()),
                E_chi_gt_0p01_grid=grid_intervals([t for t in TEMPS if errors[t]>0.01]),
                max_residual=max(r["residual"] for r in rows.values()),
                max_atom_balance=max(r["atom_balance"] for r in rows.values()),
                max_equilibrium_defect=max(r["defect"] for r in rows.values()),
                max_delta_lnZ_defect=max_z_defect))
            print(f"{label:9s} {model:24s}: max E_chi={100*errors[peak]:.6g}% at {peak} K")
    write_rows(out/"curves.csv",curves)
    write_rows(out/"summary.csv",summary)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=ROOT/"build"/"spectrum_grouping_study")
    parser.add_argument("--prepare-only",action="store_true")
    args = parser.parse_args()
    out = args.output.resolve()
    exe = (ROOT/"build"/"ryad-solver").resolve()
    database = ROOT/"data"/"molecules.json"
    if not args.prepare_only and not exe.is_file():
        parser.error(f"Build the solver first: {exe}")
    source_sha = sha256(database)
    data = json.loads(database.read_text())
    cases,descriptors = variants(data)
    out.mkdir(parents=True,exist_ok=False)
    workdirs,hashes = {},{}
    for model,variant in cases.items():
        work = out/"models"/model/"build"
        work.mkdir(parents=True)
        target = work.parent/"data"/"molecules.json"
        target.parent.mkdir()
        if model=="M2":
            shutil.copyfile(database,target)
        else:
            target.write_text(json.dumps(variant,indent=2)+"\n")
        workdirs[model] = work
        hashes[model] = sha256(target)
    head = subprocess.run(["git","rev-parse","HEAD"],cwd=ROOT,capture_output=True,text=True)
    metadata = dict(
        git_head=head.stdout.strip() if head.returncode==0 else None,
        executable_sha256=sha256(exe) if exe.is_file() else None,
        source_database_sha256=source_sha,variant_database_sha256=hashes,
        pressure_Pa=PRESSURES,temperature_K=[TEMPS[0],TEMPS[-1],50],
        cases=CASES,groups=descriptors,
        note="Only the specified N or O2 electronic records change. "
             "All energies retain the original zero; rovibrational factors are fixed.")
    (out/"metadata.json").write_text(json.dumps(metadata,indent=2)+"\n")
    for label,p in PRESSURES.items():
        folder = out/label
        folder.mkdir()
        for model in CASES:
            (folder/(model+".json")).write_text(json.dumps(config(p,"M2"),indent=2)+"\n")
    if args.prepare_only:
        print(f"Prepared configurations and isolated databases: {out}")
        return
    failures = []
    for label,p in PRESSURES.items():
        for model in CASES:
            path = out/label/(model+".json")
            with path.with_suffix(".log").open("w") as log:
                run = subprocess.run([str(exe),str(path)],cwd=workdirs[model],
                                     stdout=log,stderr=subprocess.STDOUT)
            print(f"{label}/{model}: exit {run.returncode}",flush=True)
            if run.returncode:
                failures.append(str(path))
    if failures:
        raise SystemExit("Failed runs (see logs): "+", ".join(failures))
    if sha256(database)!=source_sha or sha256(exe)!=metadata["executable_sha256"]:
        raise SystemExit("Source database or executable changed during experiment")
    for model,work in workdirs.items():
        if sha256(work.parent/"data"/"molecules.json")!=hashes[model]:
            raise SystemExit("Variant database changed during experiment: "+model)
    analyse(out,data,cases,descriptors)
    print(f"Results: {out}")


if __name__=="__main__":
    main()
