"""Saved-archive replay and independent ungrouped LP audit (no BAM scan)."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import zipfile

import numpy as np
from scipy.optimize import linprog

from genomeloom.relative_dosage import relative_dosage_from_counts
from genomeloom.topology_competition import compare_topologies
from genomeloom.joint_dosage import joint_depth_allocation

MAX_BYTES = 16 * 1024**2


def check(ok, message):
    if not ok:
        raise ValueError(message)


def close(x, y):
    return bool(np.allclose(x, y, rtol=2e-6, atol=2e-6))


def solve(c, A, b):
    # Ungrouped coefficients in original relative-depth units; use an interior
    # point method rather than the production grouped solver.
    r = linprog(c, A_ub=A, b_ub=b, bounds=(0, None), method="highs-ipm",
                options={"time_limit": 30})
    check(r.success, "Independent LP did not reach optimum: " + r.message)
    check(np.max(A@r.x-b, initial=0) <= 1e-6 * max(1., float(np.max(np.abs(b), initial=0))),
          "Independent LP feasibility differs.")
    return float(r.fun)


def audit(bundle, optimal_fraction):
    with zipfile.ZipFile(bundle) as z:
        objects = []
        for name in ("discovery.json", "exact_reconstruction.json", "primary_measurement.json", "relative_dosage.json"):
            info = z.getinfo(name)
            check(info.file_size <= MAX_BYTES, "Validation JSON exceeds size limit.")
            objects.append(json.loads(z.read(info)))
    discovery, report, measurement, dosage = objects
    check(relative_dosage_from_counts(report, discovery, measurement,
            min_segment_bp=dosage["settings"]["min_segment_bp"]) == dosage,
          "Exact dosage replay differs.")
    top = compare_topologies(report)
    paths = {p["id"]: ("Circular", p) for p in report["candidates"]}
    paths.update({p["id"]: ("Open", p) for p in top["open_candidates"]})
    result = joint_depth_allocation(dosage, optimal_fraction=optimal_fraction)
    rows = {r["segment_id"]: r for r in dosage["segment_depth"] if r["capacity_status"] == "Assessed"}
    ids = result["assessed_segments"]
    check(set(ids) == set(rows) and len(ids) == len(rows), "Assessed segment inventory differs.")
    depth = np.array([rows[i]["relative_depth"] for i in ids])
    lengths = np.array([rows[i]["length_bp"] for i in ids], dtype=float)
    weights = lengths/lengths.sum() if len(lengths) else lengths
    total = float(lengths@depth)
    print(f"{result['sample']}: exact saved dosage and topology replay — PASS")
    for s in result["scenarios"]:
        selected = [(cid,p) for cid,(kind,p) in paths.items() if s["mode"] == "Joint" or s["mode"] == kind]
        cols = [(cid,tuple(p["segment_multiplicities"].get(i,0) for i in ids)) for cid,p in selected]
        valid = [(cid,col) for cid,col in cols if any(col)]
        unassessed = [cid for cid,col in cols if not any(col)]
        names = [cid for cid,col in valid]
        A = np.array([col for cid,col in valid], dtype=float).T if valid else np.zeros((len(ids),0))
        c = A.T@weights
        rank = int(np.linalg.matrix_rank(A)) if A.size else 0
        check(s["n_candidates"] == len(selected) and s["n_assessed_candidates"] == len(valid)
              and set(s["unassessed_candidate_ids"]) == set(unassessed)
              and s["numerical_matrix_rank"] == rank
              and s["n_candidate_columns_minus_rank"] == len(valid)-rank
              and s["n_distinct_assessed_profiles"] == len({col for _,col in valid}),
              "Independent candidate/matrix inventory differs.")
        optimum = -solve(-c,A,depth) if valid and total else 0.
        expected = optimum*lengths.sum()
        check(close(expected,s["maximum_allocated_relative_bp_mass"])
              and close(total,s["total_assessed_relative_bp_mass"]),
              "Ungrouped maximum allocated mass differs.")
        check(s["maximum_allocated_fraction"] is None if not total
              else close(s["maximum_allocated_fraction"],expected/total),
              "Allocated fraction differs.")
        example = np.zeros(len(ids))
        visited = set()
        for g in s["example_group_allocation"]:
            members = g["candidate_ids"]
            check(bool(members) and all(cid in names and cid not in visited for cid in members)
                  and len(set(members))==len(members), "Invalid example profile membership.")
            v = np.array([g["segment_multiplicities"].get(i,0) for i in ids])
            check(all(np.array_equal(A[:,names.index(cid)],v) for cid in members)
                  and g["coefficient_sum"] >= 0, "Example group profile/weight differs.")
            visited.update(members)
            example += v*g["coefficient_sum"]
        check(visited==set(names)
              and np.max(example-depth,initial=0)<=1e-6*max(1.,float(depth.max(initial=0)))
              and close(lengths@example,expected), "Example allocation fails depth budget/objective.")
        check([r["segment_id"] for r in s["example_segment_allocation"]]==ids, "Example segment order differs.")
        for i,row in enumerate(s["example_segment_allocation"]):
            check(close(row["allocated_relative_depth"],example[i])
                  and close(row["observed_relative_depth"],depth[i])
                  and close(row["unallocated_relative_depth"],depth[i]-example[i]),
                  "Example segment allocation/residual differs.")
        if s["mode"] == "Joint":
            ranges = {r["candidate_id"]:r for r in result["joint_candidate_ranges"]}
            check(len(ranges)==len(selected) and set(ranges)=={cid for cid,p in selected},
                  "Joint candidate range inventory differs.")
            check(all(ranges[cid]["range_status"]=="Not_assessed" and ranges[cid]["minimum"] is None
                      and ranges[cid]["maximum"] is None for cid in unassessed),
                  "Unassessed candidate acquired a coefficient range.")
            if s["range_status"]=="Computed":
                B = np.vstack([A,-c])
                b = np.r_[depth,-optimal_fraction*optimum]
                for i,cid in enumerate(names):
                    e = np.zeros(len(names))
                    e[i]=1
                    lo,hi = (solve(e,B,b),-solve(-e,B,b)) if total else (0.,0.)
                    check(close([lo,hi],[ranges[cid]["minimum"],ranges[cid]["maximum"]]),
                          "Ungrouped candidate range differs: "+cid)
                groups = {g["group_id"]:g for g in s["example_group_allocation"]}
                for g in s["group_ranges"]:
                    e = np.array([float(cid in groups[g["group_id"]]["candidate_ids"]) for cid in names])
                    lo,hi = (solve(e,B,b),-solve(-e,B,b)) if total else (0.,0.)
                    check(close([lo,hi],[g["minimum_sum"],g["maximum_sum"]]),"Ungrouped profile sum range differs.")
                print("  All individual and pooled coefficient ranges — PASS")
        fraction = "unavailable" if not total else f"{100*expected/total:.3f}%"
        print(f"  {s['mode']} | {len(selected)} candidates | rank {rank} | allocated {fraction} — PASS")
    check(json.loads(json.dumps(result,allow_nan=False))==result,"JSON roundtrip differs.")
    return result


def validate(bundles, out, optimal_fraction=0.99):
    out = Path(out)
    check(not out.exists(),"Choose a new output directory.")
    outputs = {}
    for bundle in bundles:
        result = audit(bundle,optimal_fraction)
        sample = result["sample"]
        check(isinstance(sample,str) and sample and all(c.isalnum() or c in "_-" for c in sample)
              and sample not in outputs,"Unsafe or duplicate sample identifier.")
        outputs[sample]=result
    out.mkdir(parents=True,exist_ok=False)
    for sample,r in outputs.items():
        (out/(sample+"_joint_dosage.json")).write_text(json.dumps(r,indent=2,allow_nan=False))
    print("ALL JOINT DEPTH ALLOCATION REPLAY CHECKS PASSED")
    print("Scope: saved depth, structural and conditional optimization replay; no biological classification.")
    print("Output:",out)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bundles",nargs="+",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--optimal-fraction",type=float,default=0.99)
    a=p.parse_args()
    validate(a.bundles,a.out,a.optimal_fraction)
