"""Saved dosage replay, independent ordered-chain oracle and ungrouped LP audit."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import zipfile

import numpy as np

from genomeloom.chain_dosage import chain_aware_allocation
from genomeloom.relative_dosage import relative_dosage_from_counts
from validation.validate_joint_dosage import check, close, solve, MAX_BYTES
from validation.validate_topology_competition import validate_report


def audit(bundle,depth_fraction,chain_fraction):
    with zipfile.ZipFile(bundle) as z:
        objects=[]
        for name in ("discovery.json","exact_reconstruction.json","primary_measurement.json","relative_dosage.json"):
            info=z.getinfo(name)
            check(info.file_size<=MAX_BYTES,"Validation input too large.")
            objects.append(json.loads(z.read(info)))
    discovery,report,measurement,dosage=objects
    check(relative_dosage_from_counts(report,discovery,measurement,
              min_segment_bp=dosage["settings"]["min_segment_bp"])==dosage,"Saved dosage replay differs.")
    # Existing independent breadth-first open-walk oracle and flattened
    # orientation-aware circular/open chain matching, not production matcher.
    topo=validate_report(report)
    result=chain_aware_allocation(report,dosage,depth_fraction=depth_fraction,chain_fraction=chain_fraction)
    model=result["model"]
    candidates={p["id"]:p for p in report["candidates"]+topo["open_candidates"]}
    measured=[s for s in dosage["segment_depth"] if s["capacity_status"]=="Assessed"]
    ids=[s["segment_id"] for s in measured]
    depth=np.array([s["relative_depth"] for s in measured],dtype=float)
    lengths=np.array([s["length_bp"] for s in measured],dtype=float)
    w=lengths/lengths.sum() if len(lengths) else lengths
    total=float(lengths@depth)
    keys=[cid for cid,p in candidates.items() if any(p["segment_multiplicities"].get(sid,0) for sid in ids)]
    A=np.array([[candidates[cid]["segment_multiplicities"].get(sid,0) for cid in keys] for sid in ids],dtype=float)
    # Preserve shape for zero-row or zero-column cases.
    A=A.reshape(len(ids),len(keys))
    c=A.T@w
    maximum=-solve(-c,A,depth) if keys and total else 0.
    check(close(model["total_assessed_relative_bp_mass"],total) and
          (close(model["maximum_depth_allocated_fraction"],maximum*lengths.sum()/total)
           if total else model["maximum_depth_allocated_fraction"] is None),"Depth optimum differs.")
    B=np.vstack([A,-c])
    b=np.r_[depth,-depth_fraction*maximum]
    chains={r["chain_id"]:r for r in model["chains"]}
    evidence={r["chain_id"]:r for r in report["bam_evidence"]["chain_evidence"]}
    check(set(chains)==set(evidence),"Chain evidence inventory differs.")
    included={}
    hs={}
    scale=float(depth.max(initial=0)) or 1.
    for a in topo["chain_comparison"]["assignments"]:
        cid=a["chain_id"]
        row=chains[cid]
        check(all(row[k]==v for k,v in evidence[cid].items()) and
              row["circular_ids"]==a["circular_ids"] and row["open_ids"]==a["open_ids"],
              "Chain evidence/compatibility differs.")
        matches=set(a["circular_ids"]+a["open_ids"])
        h=np.array([float(k in matches) for k in keys])
        hs[cid]=h
        if not matches:
            expected="No_matching_explored_candidate"
        elif not np.any(h):
            expected="No_matching_assessed_candidate"
        else:
            ceiling=-solve(-h,A,depth) if total else 0.
            check(close(ceiling,row["standalone_compatible_ceiling"]),"Standalone chain ceiling differs.")
            if ceiling<=result["parameters"]["normalized_small_ceiling"]*scale:
                expected="Zero_or_numerically_small_ceiling"
            else:
                included[cid]=(h,ceiling)
                expected="Included"
        check(expected==row["status"],"Chain assessment status differs.")
    check(len(included)==model["n_objective_chains"],"Objective chain count differs.")
    if not included:
        check(model["maximum_common_ceiling_fraction"] is None,"Unexpected chain optimum.")
        print(f"{result['sample']}: no positive-capacity assessed chain; replay PASS")
        return result
    P=np.vstack([h/u for h,u in included.values()])
    # Independent optimization uses all original columns, relative-depth
    # equivalents directly, and HiGHS interior point instead of grouping.
    B2=np.vstack([np.column_stack([B,np.zeros(len(b))]),np.column_stack([-P,np.ones(len(P))]),
                  np.r_[np.zeros(len(keys)),1.]])
    b2=np.r_[b,np.zeros(len(P)),1.]
    score=-solve(np.r_[np.zeros(len(keys)),-1.],B2,b2)
    check(close(score,model["maximum_common_ceiling_fraction"]),"Common chain optimum differs.")
    F=np.vstack([B,-P]);f=np.r_[b,np.full(len(P),-chain_fraction*score)]
    for cid,(h,u) in included.items():
        row=chains[cid]
        actual=[solve(h,B,b),-solve(-h,B,b),solve(h,F,f),-solve(-h,F,f)]
        expected=[row[k] for k in ("depth_only_minimum","depth_only_maximum","chain_conditional_minimum","chain_conditional_maximum")]
        check(close(actual,expected),"Chain conditional mass range differs: "+cid)
    # Example group allocation: any member has same measured multiplicities
    # and identical compatibility, so choose first for an independent audit.
    x=np.zeros(len(keys))
    profiles={};seen=set()
    for g in model["example_group_allocation"]:
        members=g["candidate_ids"]
        check(members and not seen.intersection(members) and set(members)<=set(keys),"Invalid group membership.")
        seen.update(members)
        j=keys.index(members[0])
        for member in members:
            i=keys.index(member)
            check(np.array_equal(A[:,i],A[:,j]) and all(h[i]==h[j] for h in hs.values()),
                  "Grouped candidates have different evidence profiles.")
        check(g["segment_multiplicities"]=={s:int(v) for s,v in zip(ids,A[:,j]) if v}
              and set(g["matched_chain_ids"])=={cid for cid,h in hs.items() if h[j]},"Group profile disagrees with sources.")
        x[j]=g["coefficient_sum"]
        profiles[g["group_id"]]=members
    check(seen==set(keys) and np.min(x,initial=0)>=0 and
          np.max(F@x-f,initial=0)<=2e-6*max(1.,float(depth.max(initial=0))),"Example allocation violates joint constraints.")
    check(close(lengths@(A@x)/total,model["example_allocated_fraction"]),"Example allocated depth differs.")
    segment_rows={r["segment_id"]:r for r in model["example_segment_allocation"]}
    check(set(segment_rows)==set(ids),"Example segment inventory differs.")
    for sid,y,a in zip(ids,depth,A@x):
        v=segment_rows[sid]
        check(close([v["observed_relative_depth"],v["allocated_relative_depth"],v["unallocated_relative_depth"]],
                    [y,a,y-a]),"Example segment allocation differs.")
    for cid,(h,u) in included.items():
        check(close(chains[cid]["example_compatible_mass"],h@x) and
              close(chains[cid]["fraction_of_standalone_ceiling"],h@x/u),"Example compatible mass differs.")
    ranges={v["candidate_id"]:v for v in model["candidate_ranges"]}
    check(set(ranges)==set(candidates),"Candidate range inventory differs.")
    for cid in set(candidates)-set(keys):
        check(ranges[cid]["minimum"] is None and ranges[cid]["maximum"] is None,"Unassessed range is not null.")
    if model["range_status"]=="Computed":
        for j,cid in enumerate(keys):
            e=np.zeros(len(keys));e[j]=1
            check(close([solve(e,F,f),-solve(-e,F,f)],[ranges[cid]["minimum"],ranges[cid]["maximum"]]),
                  "Independent conditional candidate range differs: "+cid)
        for g in model["group_ranges"]:
            e=np.array([float(cid in profiles[g["group_id"]]) for cid in keys])
            check(close([solve(e,F,f),-solve(-e,F,f)],[g["minimum_sum"],g["maximum_sum"]]),
                  "Independent pooled conditional range differs.")
    check(json.loads(json.dumps(result,allow_nan=False))==result,"JSON roundtrip differs.")
    print(f"{result['sample']}: exact dosage and independent ordered-chain replay — PASS")
    print(f"  {len(chains)} observed constraints; {len(included)} included; "
          f"{model['n_multi_transition_chains']} multi-transition")
    print(f"  Depth optimum {100*model['maximum_depth_allocated_fraction']:.3f}% | "
          f"common ceiling fraction {100*score:.3f}%")
    print(f"  {model['n_distinct_depth_chain_profiles']} distinct joint profiles | "
          "ungrouped objective, chain/candidate/group ranges and example allocation — PASS")
    return result


def validate(bundles,out,depth_fraction=.99,chain_fraction=.99):
    out=Path(out)
    check(not out.exists(),"Choose a new output directory.")
    outputs={}
    for bundle in bundles:
        result=audit(bundle,depth_fraction,chain_fraction)
        sample=result["sample"]
        check(isinstance(sample,str) and sample and all(c.isalnum() or c in "_-" for c in sample)
              and sample not in outputs,"Unsafe or duplicate sample identifier.")
        outputs[sample]=result
    out.mkdir(parents=True,exist_ok=False)
    for sample,r in outputs.items():
        (out/(sample+"_chain_dosage.json")).write_text(json.dumps(r,indent=2,allow_nan=False))
    print("ALL ORDERED CHAIN-DEPTH ALLOCATION REPLAY CHECKS PASSED")
    print("Scope: saved graph compatibility and conditional LP replay only; no physical classification or biological accuracy validation.")
    print("Output:",out)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bundles",nargs="+",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--depth-fraction",type=float,default=.99)
    p.add_argument("--chain-fraction",type=float,default=.99)
    a=p.parse_args()
    validate(a.bundles,a.out,a.depth_fraction,a.chain_fraction)
