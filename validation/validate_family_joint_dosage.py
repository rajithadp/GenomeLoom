"""Replay saved live-measured dosage and fit separate bounded architecture layers.

No new BAM scan. Reproduce earlier candidate review and every live-derived
family table; replay archived segment counts, then audit grouped LPs with
independent ungrouped HiGHS-IPM solves. Only sampled group/family endpoints
are independently solved; every production LP has a numerical certificate.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import io
import json
from pathlib import Path
import tempfile
import zipfile

import numpy as np
from scipy.optimize import linprog

from genomeloom.family_dosage import ExactDepthIndex, assess_families, depth_atoms, requested_intervals
from genomeloom.family_joint_dosage import (
    SCOPE, MIN_ATOM_BP, MAX_RANGE_GROUPS, MAX_LAYER_FAMILIES, MODES,
    atom_inventory, family_columns, fit_layer,
)
from genomeloom.relative_dosage import PRIMITIVE
from validation.validate_family_dosage import (
    SAMPLES, MAX_PLAN_BYTES, _families, _plan, _strict, _identity, load_dosage,
    _audit_assessment, _manifest, _write_assessment,
)
from validation.validate_candidate_prioritisation import validate as replay_review, _same_tree
from validation.validate_reference_run_search import MAX_ARCHIVE_BYTES
from validation.validate_reference_run_topology import _sha
from validation.validate_targeted_link_audit import write_tsv
from validation.validate_evidence_recovery import check

MAX_LAYERS = 512
MAX_OBSERVATIONS = 300_000
MAX_MEMBER_BYTES = 16*1024**2
SAMPLED_GROUPS_PER_LAYER = 4
LIVE_FLAGS = ("live_bam_validation","archive_depth_windows_replay","archived_segment_count_replay",
              "live_atom_cigar_oracle","strict_graph_replay")


def _member(z,name):
    info=z.getinfo(name)
    check(info.file_size<=MAX_MEMBER_BYTES,"Live archive member exceeds bound.")
    return z.read(info)


def _read_atoms(z,sample):
    rows=csv.DictReader(io.StringIO(_member(z,sample+"/live_atom_depth.tsv").decode()),delimiter="\t")
    check(rows.fieldnames==["chrom","start0","end0","matched_primary_alignment_bases"],"Unexpected atom schema.")
    return [(r["chrom"],int(r["start0"]),int(r["end0"]),int(r["matched_primary_alignment_bases"])) for r in rows]


def independent_atom_vector(runs,atoms):
    out=[]
    for r in atoms:
        ch,a,b=r["chrom"],r["start0"],r["end0"]
        spans=[(lo,hi) for c,lo,hi,_ in runs if c==ch and lo<b and a<hi]
        ends=sorted({a,b}|{x for lo,hi in spans for x in (lo,hi) if a<x<b})
        ns={sum(lo<=x and y<=hi for lo,hi in spans) for x,y in zip(ends,ends[1:])}
        check(len(ns)==1,"Independent raw-run multiplicity changes inside measured atom.")
        out.append(ns.pop())
    return tuple(out)


def verify_live_sample(z, sample, plan, bundle, dosage_path, tmp):
    """Use raw exported integer atom counts; verify all derived saved tables."""
    m=json.loads(_member(z,sample+"/manifest.json"))
    fs=[f for f in plan["families"] if f["sample"]==sample]
    strict=_strict(bundle,sample);a=strict["source_graph"]["assembly"];k=(sample,a)
    d,old,measurement,_=load_dosage(dosage_path)
    check((d["source"]["sample"],d["source"]["assembly"])==k,"Original dosage source mismatch.")
    check(m["dosage_archive_sha256"]==_sha(dosage_path),"Original dosage archive digest differs.")
    check(all(m[f]=="PASS" for f in LIVE_FLAGS),"Live validation flag is not PASS.")
    src=m["live_source"]
    check((src["sample"],src["assembly"])==k and src["coverage_primitive"]==PRIMITIVE,"Live depth source differs.")
    _identity(strict["bam_evidence"]["source"],src)
    _identity(d["source"],src)
    raw=_read_atoms(z,sample)
    old_iv=[(s["chrom"],s["start0"],s["end0"]) for s in old["source_graph"]["segments"]]
    iv=requested_intervals(fs)
    check([r[:3] for r in raw]==depth_atoms(iv+old_iv),"Live measured atom geometry differs from plan.")
    idx=ExactDepthIndex(raw)
    for s in old["source_graph"]["segments"]:
        check(idx.count(s["chrom"],s["start0"],s["end0"])==measurement["matched_alignment_bases"][s["id"]],
              "Live atom sums do not reproduce original measured segment.")
    check(all(idx.count(c,x,y) is not None for c,x,y in iv),"Incomplete live coverage of requested intervals.")
    baseline=d["median_primary_depth"];lens=d["autosome_lengths"]
    result=assess_families(fs,{k:idx},{k:baseline},{k:lens})
    audit=_audit_assessment(fs,result,{k:raw},{k:baseline},{k:lens})
    expected=_manifest(result,audit,plan,"Live_exact_interval_sums",
        {sample:"Same_live_graph_and_coverage_stamps_header_and_saved_depth_replay_not_full_checksum"},{sample:baseline})
    check(all(m[key]==value for key,value in expected.items()) and m["n_live_atoms"]==len(raw),
          "Live manifest arithmetic or scope differs.")
    work=tmp/sample;work.mkdir()
    _write_assessment(work,result,expected)
    for name in ("families.tsv","profiles.tsv","profile_intervals.tsv"):
        check((work/name).read_bytes()==_member(z,sample+"/"+name),"Live derived table replay differs: "+name)
    atoms=atom_inventory(raw,baseline,lens)
    cols=family_columns(fs,atoms)
    # Independent raw-run endpoint partition inside each measured atom, without
    # production footprint/grouping. A constant count can persist across a
    # run boundary, so testing containment of the entire atom alone is not enough.
    independent={}
    for f in fs:
        v=independent_atom_vector(f["exact_reference_runs"],atoms)
        check(v==cols[f["family_id"]]["multiplicities"] and
              sum(n*r["length_bp"] for n,r in zip(v,atoms))==f["traversal_length_bp"],
              "Independent raw-run atom multiplicity differs.")
        independent[f["family_id"]]=(f["topology"],v)
    print(f"{sample}: live exported atoms, original segment sums, manifest and all derived tables — PASS",flush=True)
    return atoms,cols,independent,m


def _table(path):
    check(path.stat().st_size<=64*1024**2,"Saved table exceeds size bound.")
    with path.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))


def layer_inventory(summary,obs,columns):
    """Explicit layer membership, including empty layers and distinct search statuses."""
    check(0<len(summary)<=MAX_LAYERS and len(obs)<=MAX_OBSERVATIONS,"Layer inventory budget exceeded.")
    layers={}
    for r in summary:
        k=(r["sample"],r["scenario_id"],int(r["max_reference_runs"]))
        check(k not in layers and k[0] in columns,"Duplicate layer or unknown sample.")
        layers[k]=(r,[])
    for r in obs:
        k=(r["sample"],r["scenario_id"],int(r["max_reference_runs"]))
        check(k in layers,"Observation outside declared layer.")
        s,members=layers[k];f=r["family_id"]
        check(r["graph_sha256"]==s["graph_sha256"] and r["indel_budget_bp"]==s["indel_budget_bp"]
              and r["design"]==s["design"] and f in columns[k[0]],"Observed graph, design or family differs.")
        topo=columns[k[0]][f]["topology"]
        check(r["topology"]==topo and r["candidate_search_status"]==s[topo+"_search"],"Observation topology/search status differs.")
        members.append(f)
    for k,(r,ids) in layers.items():
        check(len(ids)==len(set(ids)) and len(ids)<=MAX_LAYER_FAMILIES,"Duplicate or oversized layer membership.")
        counts=Counter(columns[k[0]][f]["topology"] for f in ids)
        check(all(counts[t]==int(r["n_"+t+"_candidates"]) for t in MODES[:2]),"Layer candidate count differs.")
    return layers


def _close(a,b):
    return bool(np.allclose(a,b,rtol=3e-6,atol=3e-6))


def _solve_ungrouped(c,A,b):
    """Independent optimization in original relative-depth units, IPM."""
    r=linprog(c,A_ub=A,b_ub=b,bounds=(0,None),method="highs-ipm",options={"time_limit":30})
    check(r.success,"Independent ungrouped optimization failed: "+r.message)
    check(np.max(A@r.x-b,initial=0)<=1e-6*max(1.,float(np.max(np.abs(b),initial=0))) and
          np.min(r.x,initial=0)>=-1e-6,"Independent LP primal feasibility differs.")
    return float(r.fun)


def audit_layer(atoms, oracle_cols, family_ids, result, fraction):
    """Audit every group membership/example, all objectives and pooled ranges.

    Sample group and individual range endpoints deterministically. All production
    group ranges, whether sampled or not, are certified by the production LP.
    """
    idx=[i for i,r in enumerate(atoms) if r["capacity_status"]=="Assessed"]
    rows=[atoms[i] for i in idx]
    d=np.array([r["relative_depth"] for r in rows],dtype=float)
    lengths=np.array([r["length_bp"] for r in rows],dtype=float)
    w=lengths/lengths.sum() if len(lengths) else lengths
    total=float(lengths@d)
    ids=sorted(family_ids)
    check(result["assessed_atom_ids"]==[r["atom_id"] for r in rows],"Assessed atom inventory differs.")
    cols={f:(oracle_cols[f][0],tuple(oracle_cols[f][1][i] for i in idx)) for f in ids}
    selected=[f for f in ids if any(cols[f][1])]
    expected_groups=defaultdict(set)
    for f in selected: expected_groups[cols[f]].add(f)
    audit=Counter(mode_objectives=0,topology_range_endpoints=0,group_range_endpoints=0,family_range_endpoints=0)
    for s in result["modes"]:
        mode=s["mode"]
        all_ids=[f for f in ids if mode=="joint" or cols[f][0]==mode]
        names=[f for f in all_ids if any(cols[f][1])]
        A=np.array([cols[f][1] for f in names],dtype=float).T if names else np.zeros((len(rows),0))
        c=A.T@w;keys={cols[f] for f in names}
        opt=-_solve_ungrouped(-c,A,d) if names and total else 0.
        audit["mode_objectives"]+=1
        check(s["n_families"]==len(all_ids) and s["n_assessed_families"]==len(names)
              and s["n_unassessed_families"]==len(all_ids)-len(names)
              and s["n_topology_specific_groups"]==len(keys)
              and s["n_distinct_assessed_vectors"]==len({v for _,v in keys})
              and s["n_vectors_shared_between_topologies"]==len({v for t,v in keys if t=="circular"} &
                                                                 {v for t,v in keys if t=="open"})
              and s["n_partially_assessed_families"]==sum(
                  any(cols[f][1]) and any(n and i not in idx for i,n in enumerate(oracle_cols[f][1]))
                  for f in all_ids)
              and s["numerical_matrix_rank"]==(int(np.linalg.matrix_rank(A)) if A.size else 0)
              and _close(s["maximum_allocated_relative_bp_mass"],opt*float(lengths.sum()))
              and _close(s["total_assessed_relative_bp_mass"],total)
              and (s["maximum_allocated_fraction"] is None if not total else
                   _close(s["maximum_allocated_fraction"],opt*float(lengths.sum())/total)),
              "Independent layer objective, rank or membership differs.")
        answer=[r for r in result["atoms"] if r["mode"]==mode]
        check([r["atom_id"] for r in answer]==result["assessed_atom_ids"],"Example atom allocation inventory differs.")
        allocated=np.array([r["allocated_relative_depth"] for r in answer])
        check(_close([r["observed_relative_depth"] for r in answer],d)
              and _close([r["unallocated_relative_depth"] for r in answer],d-allocated)
              and np.max(allocated-d,initial=0)<=1e-6*max(1.,float(d.max(initial=0)))
              and np.min(allocated,initial=0)>=-1e-6 and _close(lengths@allocated,opt*lengths.sum()),
              "Example atom allocation or residual differs.")
        if mode!="joint": continue
        groups=result["groups"];by_group={g["group_id"]:g for g in groups}
        check(len(by_group)==len(groups)==len(expected_groups),"Group inventory differs.")
        example=np.zeros(len(rows));seen=set();by_f={}
        for g in groups:
            key=(g["topology"],tuple(g["assessed_multiplicities"]));fs=set(g["family_ids"])
            check(key in expected_groups and fs==expected_groups[key] and len(fs)==g["n_families"]==len(g["family_ids"])
                  and not seen.intersection(fs) and g["coefficient_sum_example"]>=0,"Example group membership differs.")
            seen.update(fs);by_f.update({f:g for f in fs})
            example+=np.array(key[1])*g["coefficient_sum_example"]
        check(seen==set(names) and _close(example,allocated),"Joint group allocation does not reproduce atom allocation.")
        B=np.vstack([A,-c]);rhs=np.r_[d,-fraction*opt]
        for p in result["topology_ranges"]:
            e=c*np.array([cols[f][0]==p["topology"] for f in names],dtype=float)
            lo,hi=(_solve_ungrouped(e,B,rhs),-_solve_ungrouped(-e,B,rhs)) if names and total and np.any(e) else (0.,0.)
            audit["topology_range_endpoints"]+=2
            check(_close([p["minimum_allocated_relative_bp_mass"],p["maximum_allocated_relative_bp_mass"]],
                         np.array([lo,hi])*lengths.sum()),"Independent pooled topology contribution range differs.")
            ex=sum(g["coefficient_sum_example"]*float(w@np.array(g["assessed_multiplicities"]))
                   for g in groups if g["topology"]==p["topology"])*lengths.sum()
            check(_close(ex,p["example_allocated_relative_bp_mass"]),"Example pooled contribution differs.")
        fr={r["family_id"]:r for r in result["families"]}
        check(len(fr)==len(ids)==len(result["families"]) and set(fr)==set(ids),"Family range inventory differs.")
        for f,r in fr.items():
            g=by_f.get(f)
            full=oracle_cols[f][1]
            all_bp=sum(n*a["length_bp"] for n,a in zip(full,atoms))
            used_bp=sum(full[i]*atoms[i]["length_bp"] for i in idx)
            status="Not_assessed" if not used_bp else "Partial" if used_bp<all_bp else "All_atoms_assessed"
            check(r["topology"]==cols[f][0] and r["atom_assessment"]==status and
                  _close(r["assessed_traversal_fraction"],used_bp/all_bp),"Family atom assessment differs.")
            if g is None:
                check(r["range_status"]=="Not_assessed" and r["minimum_coefficient"] is None and r["maximum_coefficient"] is None,
                      "Unassessed family acquired coefficient.")
            else:
                lo,hi=g["minimum_coefficient_sum"],g["maximum_coefficient_sum"]
                check(r["range_status"]==g["range_status"] and r["group_id"]==g["group_id"]
                      and r["minimum_coefficient"]==(lo if len(g["family_ids"])==1 or lo is None else 0.)
                      and r["maximum_coefficient"]==hi,"Analytical within-group family range differs.")
        if groups and s["range_status"]=="Computed":
            # Stratify the small fixed audit by topology and singleton/shared groups.
            strata=defaultdict(list)
            for g in groups: strata[g["topology"],len(g["family_ids"])>1].append(g)
            for gs in strata.values():
                for g in sorted(gs,key=lambda g:hashlib.sha256(g["group_id"].encode()).hexdigest())[:SAMPLED_GROUPS_PER_LAYER]:
                    for members,want,countkey in (
                        (set(g["family_ids"]),[g["minimum_coefficient_sum"],g["maximum_coefficient_sum"]],"group_range_endpoints"),
                        ({g["family_ids"][0]},[fr[g["family_ids"][0]]["minimum_coefficient"],fr[g["family_ids"][0]]["maximum_coefficient"]],"family_range_endpoints")):
                        e=np.array([f in members for f in names],dtype=float)
                        lo,hi=(_solve_ungrouped(e,B,rhs),-_solve_ungrouped(-e,B,rhs)) if total else (0.,0.)
                        check(_close([lo,hi],want),"Independent sampled coefficient range differs.")
                        audit[countkey]+=2
        else:
            check(all(g["minimum_coefficient_sum"] is None and g["maximum_coefficient_sum"] is None for g in groups),
                  "Budget-limited group acquired range.")
    return dict(audit)


def validate(bundle,reference_run_dir,topology_dir,candidate_dir,plan_path,dosage_bundles,live_bundle,out,
             *,optimal_fraction=.99):
    bundle,reference_run_dir,topology_dir,candidate_dir,plan_path,live_bundle,out=map(
        Path,(bundle,reference_run_dir,topology_dir,candidate_dir,plan_path,live_bundle,out))
    check(not out.exists(),"Choose a new output directory.")
    check(plan_path.stat().st_size<=MAX_PLAN_BYTES and live_bundle.stat().st_size<=MAX_ARCHIVE_BYTES,"Input exceeds size limit.")
    out.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".family_joint_",dir=out.parent) as temp:
        temp=Path(temp)
        replay_review(bundle,reference_run_dir,topology_dir,temp/"review")
        n_files=_same_tree(temp/"review",candidate_dir)
        print("Saved family review byte-for-byte replay: PASS",flush=True)
        plan=_plan(bundle,candidate_dir,_families(temp/"review/families.tsv"))
        check(json.loads(plan_path.read_text())==plan,"Saved family dosage plan differs from replay.")
        archived={}
        for p in dosage_bundles:
            d,*_=load_dosage(p);s=d["source"]["sample"]
            check(s in SAMPLES and s not in archived,"Unexpected or duplicate dosage sample.")
            archived[s]=p
        check(set(archived)==set(SAMPLES),"Missing original dosage sample.")
        atoms={};cols={};oracle={};manifests={}
        with zipfile.ZipFile(live_bundle) as z:
            names=z.namelist()
            check(len(names)==len(set(names)),"Duplicate live archive member.")
            expected={s+"/"+f for s in SAMPLES for f in
                ("manifest.json","families.tsv","profiles.tsv","profile_intervals.tsv","live_atom_depth.tsv")}
            check(set(n for n in names if not n.endswith("/"))==expected|{"commit.txt"},"Live archive inventory differs.")
            commit=_member(z,"commit.txt").decode().strip()
            check(len(commit)==40 and all(c in "0123456789abcdef" for c in commit),"Invalid recorded source commit.")
            for s in SAMPLES:
                atoms[s],cols[s],oracle[s],manifests[s]=verify_live_sample(z,s,plan,bundle,archived[s],temp)
        layers=layer_inventory(_table(topology_dir/"summary.tsv"),_table(temp/"review/observations.tsv"),cols)
        stage=temp/"reports";stage.mkdir()
        atom_input=[];summary=[];group_rows=[];family_rows=[];atom_rows=[];pooled=[];audits=Counter()
        for s in SAMPLES: atom_input.extend(dict(sample=s,**r) for r in atoms[s])
        cache={}
        for (s,scenario,bound),(r,ids) in layers.items():
            # Reuse an identical mathematical problem, not a union of families.
            key=(s,tuple(sorted(ids)))
            if key not in cache:
                x=fit_layer(atoms[s],cols[s],ids,optimal_fraction=optimal_fraction)
                audit=audit_layer(atoms[s],oracle[s],ids,x,optimal_fraction)
                cache[key]=(x,audit)
            x,audit=cache[key];audits.update(audit)
            ident=dict(sample=s,scenario_id=scenario,indel_budget_bp=r["indel_budget_bp"],design=r["design"],
                       graph_sha256=r["graph_sha256"],max_reference_runs=bound,
                       circular_search=r["circular_search"],open_search=r["open_search"])
            # Ensure uniform TSV columns across modes.
            for row in x["modes"]:
                summary.append(dict(**ident,**row) | {
                    "range_status":row.get("range_status","Not_requested_restricted_model"),
                    "minimum_relative_bp_mass_for_ranges":row.get("minimum_relative_bp_mass_for_ranges")})
            for target,name in ((group_rows,"groups"),(family_rows,"families"),(atom_rows,"atoms"),(pooled,"topology_ranges")):
                target.extend(dict(**ident,**v) for v in x[name])
            opt=x["modes"][-1]["maximum_allocated_fraction"]
            print(f"{s} {scenario} | {bound} runs | {len(ids)} families | joint "
                  f"{'unavailable' if opt is None else f'{100*opt:.3f}%'} | {x['modes'][-1]['range_status']} | independent LP PASS",flush=True)
        for name,rows in (("measured_atoms",atom_input),("summary",summary),("joint_groups",group_rows),
                          ("joint_families",family_rows),("example_atom_allocations",atom_rows),("topology_ranges",pooled)):
            write_tsv(stage/(name+".tsv"),rows,[])
        manifest=dict(scope=SCOPE,plan_sha256=plan["plan_sha256"],live_archive_sha256=_sha(live_bundle),
            source_commit=commit,source_archive_sha256=_sha(bundle),
            original_dosage_archive_sha256={s:_sha(p) for s,p in archived.items()},
            optimal_fraction=optimal_fraction,min_atom_bp=MIN_ATOM_BP,maximum_group_range_count=MAX_RANGE_GROUPS,
            sampled_groups_per_topology_and_singleton_stratum=SAMPLED_GROUPS_PER_LAYER,
            saved_family_review_files_replayed=n_files,live_derived_tables_replay="PASS",
            original_segment_sums_replay="PASS",live_bam_remeasurement="Not_performed_saved_live_counts_only",
            n_layers=len(layers),n_distinct_layer_family_sets=len(cache),n_family_layer_observations=len(family_rows),
            n_layer_mode_reports=len(summary),n_group_ranges_computed=sum(r["range_status"]=="Computed" for r in group_rows),
            n_joint_layers_by_range_status=dict(Counter(r["range_status"] for r in summary if r["mode"]=="joint")),
            atom_status_by_sample={s:dict(Counter(r["capacity_status"] for r in a)) for s,a in atoms.items()},
            independent_raw_run_columns=sum(map(len,oracle.values())),independent_lp_audit=dict(audits),
            lp_audit_status="PASS",review_order_changed=False,absolute_copy_number="Not_assessed",physical_localisation="Not_assessed")
        (stage/"manifest.json").write_text(json.dumps(manifest,indent=2,allow_nan=False)+"\n")
        check(not out.exists(),"Output directory appeared during validation.")
        stage.rename(out)
    print("ALL FAMILY JOINT DOSAGE CHECKS PASSED (saved live measurements, conditional optimization only).")
    print("Output:",out,flush=True)
    return manifest


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("bundle","reference-run-dir","topology-dir","candidate-dir","plan","live-bundle","out"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--dosage-bundles",type=Path,nargs="+",required=True)
    p.add_argument("--optimal-fraction",type=float,default=.99)
    a=p.parse_args()
    validate(a.bundle,a.reference_run_dir,a.topology_dir,a.candidate_dir,a.plan,a.dosage_bundles,a.live_bundle,a.out,
             optimal_fraction=a.optimal_fraction)
