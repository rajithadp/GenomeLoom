"""Saved-source replay and independent ungrouped structural/depth LP audit."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path
import tempfile
import zipfile

import numpy as np

from genomeloom.candidate_prioritisation import family_id
from genomeloom.family_joint_dosage import MIN_ATOM_BP, MAX_RANGE_GROUPS
from genomeloom.family_structural_dosage import SCOPE, SMALL_CEILING, structural_rows, fit_structural_layer
from validation.validate_candidate_prioritisation import validate as replay_review, _same_tree, independent_key
from validation.validate_family_dosage import SAMPLES, MAX_PLAN_BYTES, _families, _plan, load_dosage
from validation.validate_family_joint_dosage import (
    verify_live_sample, layer_inventory, _table, _member, _close, _solve_ungrouped,
)
from validation.validate_reference_run_search import MAX_ARCHIVE_BYTES
from validation.validate_reference_run_topology import _sha
from validation.validate_topology_competition import _flat, _has
from validation.validate_targeted_link_audit import write_tsv
from validation.validate_evidence_recovery import check

SAMPLES_PER_STRATUM=3


def compatibility_oracle(report, rows):
    """Independent raw token membership and ordered-window matching for each row."""
    g=report["source_graph"]
    candidates={}
    for topo in ("circular","open"):
        for p in report[topo+"_candidates"]:
            circ=topo=="circular"
            f=family_id(g["sample"],g["assembly"],circ,independent_key(p,g,circ))
            check(f not in candidates,"Duplicate independent family identity.")
            tokens=p["canonical_tokens"]
            candidates[f]=(circ,_flat(tokens,circ),{x[2] for x in tokens})
    oracle={}
    chains={c["id"]:c for c in g["chains"]}
    for r in rows:
        key=r["constraint_id"];eid=r["graph_evidence_id"]
        hits=[]
        if r["kind"]=="ordered_chain":
            if r["compatibility_status"]!="Compared_explored_candidates":
                check(r["matching_family_ids"] is None,"Unassessed chain has matches.")
                oracle[key]=None;continue
            c=chains[eid]
            needle=tuple(v for pair in zip(c["segments"],c["junctions"]) for v in pair)+(c["segments"][-1],)
            for fid,(circ,walk,_) in candidates.items():
                if circ:
                    period=walk[:-1]
                    seq=period*(1+(len(needle)+len(period)-1)//len(period))+(period[0],)
                else:seq=walk
                if _has(seq,needle):hits.append(fid)
        else:
            hits=[fid for fid,(_,_,js) in candidates.items() if eid in js]
        check(sorted(hits)==r["matching_family_ids"],"Independent raw-token compatibility differs.")
        oracle[key]=set(hits)
    return set(candidates),oracle


def audit_lp(atoms, oracle_cols, ids, oracle, result, depth_fraction, structural_fraction, prior=None, prior_topology=None):
    """Solve all independent objective/constraint and pooled range endpoints.

    Every group membership/example is checked; individual/group bounds are
    checked on a deterministic stratified subset with an ungrouped solver.
    """
    idx=[i for i,a in enumerate(atoms) if a["capacity_status"]=="Assessed"]
    rows=[atoms[i] for i in idx]
    d=np.array([a["relative_depth"] for a in rows],dtype=float)
    lens=np.array([a["length_bp"] for a in rows],dtype=float)
    L=float(lens.sum());w=lens/L if L else lens
    total=float(lens@d);scale=float(d.max(initial=0)) or 1.
    fs=sorted(ids);names=[f for f in fs if any(oracle_cols[f][1][i] for i in idx)]
    n=len(names);unknown=set(fs)-set(names)
    A=np.array([[oracle_cols[f][1][i] for i in idx] for f in names],dtype=float).T if n else np.zeros((len(idx),0))
    c=A.T@w;opt=-_solve_ungrouped(-c,A,d) if n and total else 0.
    B=np.vstack([A,-c]);rhs=np.r_[d,-depth_fraction*opt]
    summary=result["summary"]
    check(summary["n_families"]==len(fs) and summary["n_assessed_families"]==n and
          _close(summary["maximum_depth_allocated_mass"],opt*L) and
          _close(summary["minimum_depth_mass"],depth_fraction*opt*L) and
          _close(summary["total_assessed_relative_bp_mass"],total),"Independent depth objective differs.")
    if prior is not None:
        check(int(prior["n_families"])==len(fs) and _close(float(prior["maximum_allocated_relative_bp_mass"]),opt*L)
              and _close(float(prior["total_assessed_relative_bp_mass"]),total),"Prior joint depth optimum differs.")
    constraints=result["constraints"]
    check(set(oracle)=={r["constraint_id"] for r in constraints} and len(oracle)==len(constraints),
          "Constraint inventory differs.")
    hv={};positive={};ceiling_cache={}
    ca=Counter(depth_objective=1,standalone_ceiling=0,common_score=0,structural_range_endpoints=0,
               topology_range_endpoints=0,group_range_endpoints=0,family_range_endpoints=0)
    for r in constraints:
        key=r["constraint_id"];m=oracle[key]
        h=np.array([float(m is not None and f in m) for f in names]);hv[key]=h
        if m is None: expected="Compatibility_not_assessed"
        elif not m: expected="No_matching_explored_family"
        elif not np.any(h): expected="No_matching_assessed_family"
        else:
            sig=tuple(h)
            if sig not in ceiling_cache:ceiling_cache[sig]=-_solve_ungrouped(-h,A,d) if total else 0.
            u=ceiling_cache[sig];ca["standalone_ceiling"]+=1
            check(_close(r["standalone_ceiling"],u),"Independent standalone ceiling differs.")
            expected="Zero_or_numerically_small_ceiling" if u<=SMALL_CEILING*scale else "Included"
            if expected=="Included":positive[sig]=u
        if expected in ("Compatibility_not_assessed","No_matching_explored_family","No_matching_assessed_family"):
            check(r["standalone_ceiling"] is None,"Unassessed constraint acquired a ceiling.")
        check(r["status"]==expected and r["n_matching_assessed_families"]==(None if m is None else len(m-unknown))
              and r["n_matching_unassessed_families"]==(None if m is None else len(m&unknown)),
              "Constraint status or compatibility count differs.")
    check(summary["n_included_constraints"]==sum(r["status"]=="Included" for r in constraints) and
          summary["n_distinct_objective_profiles"]==len(positive),"Objective profile count differs.")
    finalB=B;finalrhs=rhs;score=None
    if positive:
        # Use original relative-depth units and individual family columns.
        P=np.array([np.array(h)/u for h,u in positive.items()])
        aug=np.vstack([np.column_stack([B,np.zeros(len(rhs))]),np.column_stack([-P,np.ones(len(P))]),
                       np.r_[np.zeros(n),1.]])
        rr=np.r_[rhs,np.zeros(len(P)),1.]
        score=-_solve_ungrouped(np.r_[np.zeros(n),-1.],aug,rr)
        ca["common_score"]+=1
        check(_close(summary["maximum_common_ceiling_fraction"],score) and
              _close(summary["minimum_common_ceiling_fraction"],structural_fraction*score),"Independent common optimum differs.")
        # Use the reported floor after checking it against the independent optimum.
        finalB=np.vstack([B,-P]);finalrhs=np.r_[rhs,np.full(len(P),-summary["minimum_common_ceiling_fraction"])]
    else:
        check(summary["maximum_common_ceiling_fraction"] is None and summary["minimum_common_ceiling_fraction"] is None,
              "Absent structural objective acquired a score.")
    def bounds(h,mat,rhs):
        if not n or not total or not np.any(h):return [0.,0.]
        return [_solve_ungrouped(h,mat,rhs),-_solve_ungrouped(-h,mat,rhs)]
    range_cache={}
    for r in constraints:
        if r["status"]!="Included":
            check(all(r[k] is None for k in ("depth_minimum","depth_maximum","structural_minimum","structural_maximum")),
                  "Excluded constraint acquired optimized range.")
            continue
        h=hv[r["constraint_id"]];k=tuple(h)
        if k not in range_cache:range_cache[k]=bounds(h,B,rhs)+bounds(h,finalB,finalrhs)
        want=[r[i] for i in ("depth_minimum","depth_maximum","structural_minimum","structural_maximum")]
        check(_close(want,range_cache[k]),"Independent structural constraint ranges differ.")
        ca["structural_range_endpoints"]+=4
    for p in result["topology_ranges"]:
        t=p["topology"];h=c*np.array([oracle_cols[f][0]==t for f in names])
        lo,hi=np.array(bounds(h,B,rhs))*L;ca["topology_range_endpoints"]+=2
        check(_close([lo,hi],[p["depth_min_mass"],p["depth_max_mass"]]),"Depth-only pooled range differs.")
        if prior_topology is not None:
            old=prior_topology[t]
            check(_close([lo,hi],[float(old["minimum_allocated_relative_bp_mass"]),float(old["maximum_allocated_relative_bp_mass"])]),
                  "Prior joint topology range differs.")
        if positive:
            lo,hi=np.array(bounds(h,finalB,finalrhs))*L;ca["topology_range_endpoints"]+=2
            check(_close([lo,hi],[p["structural_min_mass"],p["structural_max_mass"]]),"Conditioned topology range differs.")
        else:check(p["structural_min_mass"] is None and p["structural_max_mass"] is None,"Topology range without objective.")
    # Rebuild every signature and allocation from independent ungrouped columns.
    expected=defaultdict(set)
    for j,f in enumerate(names):
        k=(oracle_cols[f][0],tuple(int(x) for x in A[:,j]),tuple(r["constraint_id"] for r in constraints if hv[r["constraint_id"]][j]))
        expected[k].add(f)
    groups=result["groups"];fr={r["family_id"]:r for r in result["families"]}
    check(len(fr)==len(fs)==len(result["families"]) and set(fr)==set(fs) and len(expected)==len(groups)
          and len({g["group_id"] for g in groups})==len(groups),"Family or group inventory differs.")
    witness=np.zeros(n);seen=set()
    for g in groups:
        key=(g["topology"],tuple(g["assessed_multiplicities"]),tuple(g["matched_constraint_ids"]))
        members=set(g["family_ids"])
        check(key in expected and members==expected[key] and len(members)==len(g["family_ids"])
              and not seen.intersection(members),"Independent structural group membership differs.")
        seen.update(members)
        if positive:
            check(g["coefficient_sum_example"]>=0,"Negative example coefficient.")
            witness[names.index(sorted(members)[0])]=g["coefficient_sum_example"]
        else:check(g["coefficient_sum_example"] is None,"Example without structural objective.")
        for f in members:
            r=fr[f];lo,hi=g["minimum_coefficient_sum"],g["maximum_coefficient_sum"]
            check(r["group_id"]==g["group_id"] and r["range_status"]==g["range_status"]
                  and r["minimum_coefficient"]==(lo if len(members)==1 or lo is None else 0.)
                  and r["maximum_coefficient"]==hi,"Analytical family range differs.")
    check(seen==set(names),"Missing assessed family.")
    for f in unknown:
        r=fr[f];check(r["range_status"]=="Not_assessed" and r["minimum_coefficient"] is None
                      and r["maximum_coefficient"] is None,"Unassessed family acquired bounds.")
    if positive:
        check(np.max(finalB@witness-finalrhs,initial=0)<=1e-6*max(1.,scale)
              and _close(summary["example_allocated_mass"],float(lens@(A@witness))),"Example violates depth/structural floor.")
        check([r["atom_id"] for r in result["atoms"]]==[r["atom_id"] for r in rows]
              and _close(A@witness,[r["allocated_relative_depth"] for r in result["atoms"]]),"Example atom allocation differs.")
        for r in constraints:
            if r["status"]=="Included":
                check(_close(r["example_compatible_coefficient"],hv[r["constraint_id"]]@witness),"Example constraint coefficient differs.")
    if summary["range_status"]=="Computed":
        strata=defaultdict(list)
        for g in groups:strata[g["topology"],len(g["family_ids"])>1].append(g)
        for gs in strata.values():
            for g in sorted(gs,key=lambda g:hashlib.sha256(g["group_id"].encode()).hexdigest())[:SAMPLES_PER_STRATUM]:
                for members,want,countkey in (
                    (set(g["family_ids"]),[g["minimum_coefficient_sum"],g["maximum_coefficient_sum"]],"group_range_endpoints"),
                    ({g["family_ids"][0]},[fr[g["family_ids"][0]]["minimum_coefficient"],fr[g["family_ids"][0]]["maximum_coefficient"]],"family_range_endpoints")):
                    e=np.array([f in members for f in names],dtype=float)
                    check(_close(bounds(e,finalB,finalrhs),want),"Independent sampled coefficient endpoints differ.")
                    ca[countkey]+=2
    else:check(all(g["minimum_coefficient_sum"] is None and g["maximum_coefficient_sum"] is None for g in groups),
               "Uncomputed group acquired bounds.")
    return dict(ca)


def validate(bundle,reference_run_dir,topology_dir,candidate_dir,plan_path,dosage_bundles,live_bundle,joint_dir,out,
             *,structural_fraction=.99):
    bundle,reference_run_dir,topology_dir,candidate_dir,plan_path,live_bundle,joint_dir,out=map(
        Path,(bundle,reference_run_dir,topology_dir,candidate_dir,plan_path,live_bundle,joint_dir,out))
    check(not out.exists(),"Choose a new output directory.")
    check(plan_path.stat().st_size<=MAX_PLAN_BYTES and live_bundle.stat().st_size<=MAX_ARCHIVE_BYTES
          and (joint_dir/"manifest.json").stat().st_size<=MAX_PLAN_BYTES,"Input exceeds size limit.")
    pm=json.loads((joint_dir/"manifest.json").read_text())
    check(pm["lp_audit_status"]==pm["live_derived_tables_replay"]=="PASS" and
          pm["source_archive_sha256"]==_sha(bundle) and pm["live_archive_sha256"]==_sha(live_bundle)
          and pm["min_atom_bp"]==MIN_ATOM_BP,"Prior joint source or status differs.")
    depth_fraction=pm["optimal_fraction"]
    out.parent.mkdir(parents=True,exist_ok=True)
    evidence_layers={}
    def collect(ident,r,c,ev):
        key=(ident["sample"],ident["scenario_id"],ident["max_reference_runs"])
        check(key not in evidence_layers,"Duplicate structural layer.")
        ids,rows=structural_rows(r,ev)
        fs,oracle=compatibility_oracle(r,rows)
        check(set(ids)==fs,"Independent structural family inventory differs.")
        evidence_layers[key]=(ids,rows,oracle)
    with tempfile.TemporaryDirectory(prefix=".family_structural_",dir=out.parent) as temp:
        temp=Path(temp)
        replay_review(bundle,reference_run_dir,topology_dir,temp/"review",on_comparison=collect)
        n_files=_same_tree(temp/"review",candidate_dir)
        print("Saved family review and structural compatibility replay: PASS",flush=True)
        plan=_plan(bundle,candidate_dir,_families(temp/"review/families.tsv"))
        check(json.loads(plan_path.read_text())==plan and pm["plan_sha256"]==plan["plan_sha256"],"Saved family plan differs.")
        archived={}
        for p in dosage_bundles:
            d,*_=load_dosage(p);s=d["source"]["sample"]
            check(s in SAMPLES and s not in archived,"Unexpected or duplicate dosage sample.")
            archived[s]=p
        check(set(archived)==set(SAMPLES) and pm["original_dosage_archive_sha256"]=={s:_sha(p) for s,p in archived.items()},
              "Previous dosage archive digests differ.")
        atoms={};cols={};oracle_cols={}
        with zipfile.ZipFile(live_bundle) as z:
            names=z.namelist()
            expected={s+"/"+f for s in SAMPLES for f in ("manifest.json","families.tsv","profiles.tsv","profile_intervals.tsv","live_atom_depth.tsv")}
            check(len(names)==len(set(names)) and set(n for n in names if not n.endswith("/"))==expected|{"commit.txt"},
                  "Live archive inventory differs.")
            check(_member(z,"commit.txt").decode().strip()==pm["source_commit"],"Live source commit differs.")
            for s in SAMPLES:
                atoms[s],cols[s],oracle_cols[s],_=verify_live_sample(z,s,plan,bundle,archived[s],temp)
        atom_input=[dict(sample=s,**a) for s in SAMPLES for a in atoms[s]]
        write_tsv(temp/"measured_atoms.tsv",atom_input,[])
        check(_sha(temp/"measured_atoms.tsv")==_sha(joint_dir/"measured_atoms.tsv"),"Prior fixed atom universe differs.")
        layers=layer_inventory(_table(topology_dir/"summary.tsv"),_table(temp/"review/observations.tsv"),cols)
        def key(r):return r["sample"],r["scenario_id"],int(r["max_reference_runs"])
        jrows=[r for r in _table(joint_dir/"summary.tsv") if r["mode"]=="joint"]
        previous={key(r):r for r in jrows}
        tr=_table(joint_dir/"topology_ranges.tsv");pt=defaultdict(dict)
        for r in tr:
            k=key(r);t=r["topology"]
            check(t in ("circular","open") and t not in pt[k],"Duplicate prior topology range.")
            pt[k][t]=r
        check(set(layers)==set(evidence_layers)==set(previous)==set(pt) and
              len(layers)==len(jrows)==pm["n_layers"],"Prior layer set differs.")
        stage=temp/"reports";stage.mkdir()
        summary=[];constraints=[];topo=[];groups=[];families=[];allocation=[];audits=Counter()
        for k,(r,ids) in layers.items():
            s,scenario,bound=k;old=previous[k];old_top=pt[k]
            for prior in (old,*old_top.values()):
                check(all(prior[x]==r[x] for x in ("graph_sha256","indel_budget_bp","design","circular_search","open_search")),
                      "Prior joint graph identity or search status differs.")
            f,ev,oracle=evidence_layers[k]
            check(set(f)==set(ids) and all(f[fid]==cols[s][fid]["topology"] for fid in ids),"Structural layer differs from prior family review.")
            fit=fit_structural_layer(atoms[s],cols[s],ids,ev,depth_fraction=depth_fraction,structural_fraction=structural_fraction)
            audit=audit_lp(atoms[s],oracle_cols[s],ids,oracle,fit,depth_fraction,structural_fraction,old,old_top)
            audits.update(audit)
            ident=dict(sample=s,scenario_id=scenario,indel_budget_bp=r["indel_budget_bp"],design=r["design"],
                       graph_sha256=r["graph_sha256"],max_reference_runs=bound,
                       circular_search=r["circular_search"],open_search=r["open_search"])
            summary.append(dict(**ident,**fit["summary"]))
            for target,name in ((constraints,"constraints"),(topo,"topology_ranges"),(groups,"groups"),(families,"families"),(allocation,"atoms")):
                target.extend(dict(**ident,**v) for v in fit[name])
            score=fit["summary"]["maximum_common_ceiling_fraction"]
            print(f"{s} {scenario} | {bound} runs | {len(ids)} families | "
                  f"{fit['summary']['n_distinct_objective_profiles']} distinct constraints | "
                  f"common {'unavailable' if score is None else f'{100*score:.3f}%'} | independent LP PASS",flush=True)
        for name,rows in (("measured_atoms",atom_input),("summary",summary),("constraints",constraints),("topology_ranges",topo),
                          ("structural_groups",groups),("structural_families",families),("example_atom_allocations",allocation)):
            write_tsv(stage/(name+".tsv"),rows,[])
        manifest=dict(scope=SCOPE,plan_sha256=plan["plan_sha256"],source_archive_sha256=_sha(bundle),
            live_archive_sha256=_sha(live_bundle),prior_joint_manifest_sha256=_sha(joint_dir/"manifest.json"),
            depth_fraction=depth_fraction,structural_fraction=structural_fraction,small_ceiling_normalized=SMALL_CEILING,
            min_atom_bp=MIN_ATOM_BP,maximum_group_range_count=MAX_RANGE_GROUPS,
            sampled_groups_per_topology_and_singleton_stratum=SAMPLES_PER_STRATUM,
            saved_family_review_files_replayed=n_files,live_derived_tables_replay="PASS",
            original_segment_sums_replay="PASS",prior_joint_objective_and_topology_ranges="PASS",
            live_bam_remeasurement="Not_performed_saved_live_counts_only",
            n_layers=len(layers),n_family_layer_observations=len(families),n_structural_constraint_layer_rows=len(constraints),
            n_variant_constraint_layer_rows=sum(r["kind"]=="variant" for r in constraints),
            n_chain_constraint_layer_rows=sum(r["kind"]=="ordered_chain" for r in constraints),
            n_multi_transition_chain_layer_rows=sum(r["kind"]=="ordered_chain" and r["n_transitions"]>1 for r in constraints),
            n_included_constraint_layer_rows=sum(r["status"]=="Included" for r in constraints),
            n_distinct_objective_profiles_across_layers=sum(r["n_distinct_objective_profiles"] for r in summary),
            constraint_status_counts=dict(Counter(r["status"] for r in constraints)),
            layer_range_status_counts=dict(Counter(r["range_status"] for r in summary)),
            n_groups_with_computed_ranges=sum(r["range_status"]=="Computed" for r in groups),
            independent_raw_token_compatibility="PASS",independent_lp_audit=dict(audits),lp_audit_status="PASS",
            review_order_changed=False,absolute_copy_number="Not_assessed",physical_localisation="Not_assessed")
        (stage/"manifest.json").write_text(json.dumps(manifest,indent=2,allow_nan=False)+"\n")
        check(not out.exists(),"Output directory appeared during validation.")
        stage.rename(out)
    print("ALL FAMILY STRUCTURAL DOSAGE CHECKS PASSED (conditional compatibility and saved depths only).")
    print("Output:",out,flush=True)
    return manifest


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("bundle","reference-run-dir","topology-dir","candidate-dir","plan","live-bundle","joint-dir","out"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--dosage-bundles",type=Path,nargs="+",required=True)
    p.add_argument("--structural-fraction",type=float,default=.99)
    a=p.parse_args()
    validate(a.bundle,a.reference_run_dir,a.topology_dir,a.candidate_dir,a.plan,a.dosage_bundles,
             a.live_bundle,a.joint_dir,a.out,structural_fraction=a.structural_fraction)
