"""Experimental structural-compatibility-conditioned family relative-depth model."""
from __future__ import annotations

from collections import defaultdict
import math
import time

import numpy as np

from genomeloom.candidate_prioritisation import architecture_key, family_id
from genomeloom.family_dosage import digest
from genomeloom.family_joint_dosage import MAX_LAYER_FAMILIES, MAX_RANGE_GROUPS, TIME_BUDGET_SECONDS, _range
from genomeloom.joint_dosage import _solve, TOL

SCOPE = (
    "Within a single emitted graph/run-bound family inventory and fixed assessed live atoms, "
    "retain a declared fraction of maximum allocated relative-depth-bp mass. Binary compatibility "
    "with accepted variant links and exact ordered chains contributes each family coefficient once "
    "per constraint, irrespective of occurrence or embedding count. Compute standalone compatible "
    "coefficient ceilings under depth caps alone; maximize the minimum fraction of each numerically "
    "positive ceiling at the depth floor. Identical compatible-column sets share the objective row. "
    "Condition ranges on a declared fraction of the common score. Read-key counts and strict/recovered "
    "counts are descriptive, not weights, independent likelihoods or calibrated abundance. No new "
    "read linking, assignment, thresholds, graph or ranking changes; unmatched/unassessed/zero-capacity "
    "constraints are retained and explicitly excluded. Partial atoms and incomplete candidate enumeration "
    "limit the model. Conditional compatibility capacities and ranges are not a physical classification, "
    "absolute CN, molecule counts, statistical confidence or biological accuracy."
)
MAX_CONSTRAINTS = 128
SMALL_CEILING = 1e-6 # in units of maximum assessed depth


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def structural_rows(report, evidence):
    """Export exact family-level variant and chain compatibility with support provenance.

    Caller must supply the replayed reference-run report and corresponding saved
    BAM evidence (validation independently checks token/chain assignments).
    """
    g=report["source_graph"]
    check(g==evidence["graph"],"Graph and BAM evidence geometry differ.")
    variants={j["id"]:j for j in g["junctions"] if j["kind"]=="variant"}
    vr=[j for j in evidence["junction_evidence"] if j["kind"]=="variant"]
    v={j["junction_id"]:j for j in vr}
    chains={c["id"]:c for c in g["chains"]}
    cr=evidence["chain_evidence"]; ce={c["chain_id"]:c for c in cr}
    check(len(v)==len(vr) and set(v)==set(variants) and len(ce)==len(cr) and set(ce)==set(chains),
          "Structural evidence inventory differs.")
    ids={};path={}
    for topo in ("circular","open"):
        for p in report[topo+"_candidates"]:
            fid=family_id(g["sample"],g["assembly"],topo=="circular",architecture_key(p,topo=="circular"))
            check(p["id"] not in path and fid not in ids,"Duplicate structural family identity.")
            path[p["id"]]=(fid,topo,p);ids[fid]=topo
    rows=[]
    for jid,j in sorted(v.items()):
        count=j["n_distinct_read_keys"]
        orig=j.get("n_original_strict_read_keys",count)
        recovered=j.get("n_experimental_recovered_read_keys",0)
        check(all(type(n) is int and n>=0 for n in (count,orig,recovered)) and count>0
              and max(orig,recovered)<=count<=orig+recovered,"Invalid variant read-key union counts.")
        gv=variants[jid]
        check(all(j[side+"_segment"]==gv[side]["segment"] and j[side+"_side"]==gv[side]["side"]
                  for side in ("a","b")),"Variant endpoint evidence differs.")
        hits=sorted(f for f,t,p in path.values() if p["junction_multiplicities"].get(jid,0)>0)
        rows.append(dict(constraint_id="variant:"+jid,kind="variant",graph_evidence_id=jid,
            n_transitions=1,n_distinct_read_keys=count,n_original_strict_read_keys=orig,
            n_experimental_recovered_read_keys=recovered,junction_ids=[jid],
            segments=None,boundaries=[j["boundary_a"],j["boundary_b"]],
            matching_family_ids=hits,compatibility_status="Compared_explored_candidates"))
    cc=report["chain_comparison"]; known=cc["status"]=="Compared_explored_candidates"
    ar=cc["assignments"]; assignments={x["chain_id"]:x for x in ar}
    check(len(ar)==len(assignments) and set(assignments)==set(chains),"Chain assignment inventory differs.")
    for cid,c in sorted(chains.items()):
        r=ce[cid];a=assignments[cid]
        check(r["segments"]==c["segments"] and r["junctions"]==c["junctions"]
              and r["n_transitions"]==len(c["junctions"]) and type(r["n_distinct_read_keys"]) is int
              and r["n_distinct_read_keys"]>0,"Ordered chain evidence differs.")
        hits=None
        if known:
            hits=[]
            for topo in ("circular","open"):
                candidates=a[topo+"_ids"]
                check(candidates is not None and len(candidates)==len(set(candidates)) and
                      all(p in path and path[p][1]==topo for p in candidates),"Invalid chain candidate IDs.")
                hits.extend(path[p][0] for p in candidates)
            hits=sorted(hits)
        rows.append(dict(constraint_id="chain:"+cid,kind="ordered_chain",graph_evidence_id=cid,
            n_transitions=r["n_transitions"],n_distinct_read_keys=r["n_distinct_read_keys"],
            n_original_strict_read_keys=None,n_experimental_recovered_read_keys=None,
            junction_ids=c["junctions"],segments=c["segments"],boundaries=None,
            matching_family_ids=hits,compatibility_status=cc["status"]))
    check(len(rows)<=MAX_CONSTRAINTS,"Structural constraint work limit exceeded.")
    return ids,rows


def fit_structural_layer(atoms, columns, family_ids, evidence_rows, *, depth_fraction=.99, structural_fraction=.99):
    """Grouped normalized LP over one layer, with all excluded rows explicit."""
    check(all(type(x) in (float,int) and math.isfinite(x) and .9<=x<=1 for x in (depth_fraction,structural_fraction)),
          "Optimum fractions must be 0.90–1.00.")
    ids=sorted(family_ids)
    check(len(ids)<=MAX_LAYER_FAMILIES and len(set(ids))==len(ids) and all(f in columns for f in ids),
          "Invalid/oversized layer family inventory.")
    check(len(evidence_rows)<=MAX_CONSTRAINTS and len({r["constraint_id"] for r in evidence_rows})==len(evidence_rows),
          "Invalid structural constraint inventory.")
    matched=[]
    for r in evidence_rows:
        f=r["matching_family_ids"]
        check((f is None and r["compatibility_status"]!="Compared_explored_candidates") or
              (f is not None and r["compatibility_status"]=="Compared_explored_candidates"
               and len(f)==len(set(f)) and set(f)<=set(ids)),"Unknown or cross-layer compatibility.")
        matched.append(None if f is None else set(f))
    idx=[i for i,r in enumerate(atoms) if r["capacity_status"]=="Assessed"]
    rows=[atoms[i] for i in idx]
    d=np.array([r["relative_depth"] for r in rows],dtype=float)
    lens=np.array([r["length_bp"] for r in rows],dtype=float)
    w=lens/lens.sum() if len(lens) else lens
    scale=float(d.max(initial=0)) or 1.
    b=d/scale; total=float(lens@d); mass_scale=scale*float(lens.sum())
    deadline=time.monotonic()+TIME_BUDGET_SECONDS
    groups=defaultdict(list); unassessed=set()
    for f in ids:
        c=columns[f];v=tuple(c["multiplicities"][i] for i in idx)
        check(c["topology"] in ("circular","open"),"Invalid topology.")
        if not any(v):
            unassessed.add(f);continue
        h=tuple(int(m is not None and f in m) for m in matched)
        groups[c["topology"],v,h].append(f)
    keys=sorted(groups);n=len(keys)
    M=np.array([k[1] for k in keys],dtype=float).T if n else np.zeros((len(rows),0))
    H=np.array([k[2] for k in keys],dtype=float).T if n else np.zeros((len(matched),0))
    c=M.T@w
    base,_,_= _solve(-c,M,b,deadline) if n and total else (np.zeros(n),0.,0.)
    maximum=float(c@base);B=np.vstack([M,-c]);rhs=np.r_[b,-depth_fraction*maximum]
    cache={};included={};er=[]
    for r,m,h in zip(evidence_rows,matched,H):
        row=dict(r,n_matching_assessed_families=None if m is None else len(m-unassessed),
                 n_matching_unassessed_families=None if m is None else len(m&unassessed),
                 standalone_ceiling=None,objective_profile_id=None,depth_minimum=None,depth_maximum=None,
                 structural_minimum=None,structural_maximum=None,example_compatible_coefficient=None)
        if m is None: status="Compatibility_not_assessed"
        elif not m: status="No_matching_explored_family"
        elif not np.any(h): status="No_matching_assessed_family"
        else:
            key=tuple(int(x) for x in h)
            if key not in cache:
                _,neg,_=_solve(-h,M,b,deadline) if total else (None,0.,0.)
                cache[key]=max(0.,-neg)
            u=cache[key];row["standalone_ceiling"]=u*scale
            if u<=SMALL_CEILING: status="Zero_or_numerically_small_ceiling"
            else:
                status="Included";included[key]=u
                row["objective_profile_id"]="GL-struct-constraint-"+digest(key)[:24]
        row["status"]=status;er.append(row)
    score=floor=None; witness=base; final_B=B;final_rhs=rhs
    if included:
        P=np.array([np.array(h)/u for h,u in included.items()])
        aug=np.vstack([np.column_stack([B,np.zeros(len(rhs))]),
                       np.column_stack([-P,np.ones(len(P))]),np.r_[np.zeros(n),1.]])
        rr=np.r_[rhs,np.zeros(len(P)),1.]
        sol,_,_=_solve(np.r_[np.zeros(n),-1.],aug,rr,deadline)
        score=min(1.,max(0.,float(sol[-1])));floor=structural_fraction*score
        witness=sol[:-1]
        final_B=np.vstack([B,-P]);final_rhs=np.r_[rhs,np.full(len(P),-floor)]
        check(np.max(final_B@witness-final_rhs,initial=0)<=TOL,"Structural optimization witness violates floor.")
    range_cache={}
    for row,h in zip(er,H):
        if row["status"]!="Included":continue
        key=tuple(int(x) for x in h)
        if key not in range_cache:
            range_cache[key]=(*_range(h,B,rhs,deadline),*_range(h,final_B,final_rhs,deadline))
        lo,hi,new_lo,new_hi=range_cache[key]
        row.update(depth_minimum=lo*scale,depth_maximum=hi*scale,
                   structural_minimum=new_lo*scale,structural_maximum=new_hi*scale,
                   example_compatible_coefficient=float(h@witness)*scale)
    topo_rows=[]
    for t in ("circular","open"):
        obj=c*np.array([k[0]==t for k in keys])
        lo,hi=_range(obj,B,rhs,deadline) if n and total else (0.,0.)
        new_lo,new_hi=(_range(obj,final_B,final_rhs,deadline) if included and total else (lo,hi))
        check(new_lo>=lo-TOL and new_hi<=hi+TOL,"Conditioned topology range exceeds depth-only range.")
        topo_rows.append(dict(topology=t,depth_min_mass=lo*mass_scale,depth_max_mass=hi*mass_scale,
            structural_min_mass=new_lo*mass_scale if included else None,
            structural_max_mass=new_hi*mass_scale if included else None,
            depth_min_fraction=lo*mass_scale/total if total else None,
            depth_max_fraction=hi*mass_scale/total if total else None,
            structural_min_fraction=new_lo*mass_scale/total if included and total else None,
            structural_max_fraction=new_hi*mass_scale/total if included and total else None,
            example_mass=float(obj@witness)*mass_scale if included else None))
    range_status=("No_structural_objective" if not included else
                  "Computed" if n<=MAX_RANGE_GROUPS else "Not_computed_group_budget")
    gr=[];fr=[]
    for j,k in enumerate(keys):
        t,v,h=k;members=groups[k];gid="GL-struct-"+digest(k)[:24]
        if range_status=="Computed":
            e=np.zeros(n);e[j]=1.
            lo,hi=_range(e,final_B,final_rhs,deadline);lo*=scale;hi*=scale
        else:lo=hi=None
        gr.append(dict(group_id=gid,topology=t,assessed_multiplicities=list(v),
            matched_constraint_ids=[r["constraint_id"] for r,bit in zip(er,h) if bit],
            family_ids=members,coefficient_sum_example=float(witness[j]*scale) if included else None,
            minimum_coefficient_sum=lo,maximum_coefficient_sum=hi,range_status=range_status))
        for f in members:
            fr.append(dict(family_id=f,topology=t,group_id=gid,atom_assessment=columns[f]["status"],
                minimum_coefficient=lo if len(members)==1 or lo is None else 0.,maximum_coefficient=hi,range_status=range_status))
    for f in sorted(unassessed):
        fr.append(dict(family_id=f,topology=columns[f]["topology"],group_id=None,atom_assessment="Not_assessed",
                       minimum_coefficient=None,maximum_coefficient=None,range_status="Not_assessed"))
    a=M@witness*scale
    summary=dict(n_families=len(ids),n_assessed_families=len(ids)-len(unassessed),n_distinct_depth_structural_groups=n,
        n_constraints=len(er),n_variant_constraints=sum(r["kind"]=="variant" for r in er),
        n_chain_constraints=sum(r["kind"]=="ordered_chain" for r in er),
        n_multi_transition_chains=sum(r["kind"]=="ordered_chain" and r["n_transitions"]>1 for r in er),
        n_included_constraints=sum(r["status"]=="Included" for r in er),n_distinct_objective_profiles=len(included),
        total_assessed_relative_bp_mass=total,maximum_depth_allocated_mass=maximum*mass_scale,
        maximum_depth_allocated_fraction=maximum*mass_scale/total if total else None,
        minimum_depth_mass=depth_fraction*maximum*mass_scale,maximum_common_ceiling_fraction=score,
        minimum_common_ceiling_fraction=floor,example_allocated_mass=float(lens@a) if included else None,
        status="Optimized" if included else "No_positive_capacity_structural_constraint",range_status=range_status)
    return dict(summary=summary,constraints=er,topology_ranges=topo_rows,groups=gr,
                families=sorted(fr,key=lambda r:r["family_id"]),
                atoms=[dict(atom_id=r["atom_id"],observed_relative_depth=float(y),
                            allocated_relative_depth=float(z) if included else None) for r,y,z in zip(rows,d,a)])
