"""Experimental sequence-supported overlap recovery + coherent port projection.

Run on the frozen synthetic panel without opening the truth directory; evaluate
all conditional scenarios separately. No production settings or baseline edits.
"""
from __future__ import annotations

import argparse
import csv
import json
from collections import defaultdict
from dataclasses import asdict
from pathlib import Path
import tempfile

from genomeloom.analysis_job import _same_inputs
from genomeloom.ambiguity_graph import ambiguity_components, scenario_plan, selected_read_pairs
from genomeloom.bam_reconstruction import (
    Region, EvidenceSettings, read_bam_evidence_records, build_graph_from_records,
)
from genomeloom.independent_simulation import (
    TOLERANCES, sha256, write_json, truth_pairs, pair_matches, maximum_matching,
    metrics, candidate_runs, traversal_matches,
)
from genomeloom.indel_anchor_evidence import audit_indel_anchors, sequence_track
from genomeloom.reference_run_search import reconstruct_reference_runs
from validation.run_independent_simulation import LIMITS, graph_pairs, load, require
from validation.validate_breakpoint_clustering import exact_inventory
from validation.validate_coherent_ports import independent_reference_check
from validation.validate_overlap_evidence import OverlapCapture
from validation.validate_terminal_anchors import sequence_masks

BUDGETS = (0, 2)
PORT_TOLERANCE = 20
SCOPE = ("Conditional single-overlap exact-anchor scenarios followed by coherent port projection. "
         "Each recovered read contributes one selected transition. All declared scenario results "
         "are retained, not ranked using truth. Development benchmark, not a held-out test.")


def equal(a,b):
    return json.dumps(a,sort_keys=True,allow_nan=False)==json.dumps(b,sort_keys=True,allow_nan=False)


def pair(row):
    return tuple(sorted((tuple(row["boundary_a"]),tuple(row["boundary_b"]))))


def check_joint_projection(ev,strict_support,chosen,threshold):
    """Independently union strict and chosen read keys over the reported input partition."""
    added=defaultdict(set)
    for key,p in chosen.items():
        added[p].add(key)
    require(not (set(chosen) & set().union(*strict_support.values())),
            "Recovered key also used as strict evidence.")
    raw=set(strict_support)|set(added)
    projection=ev["coherent_port_projection"]
    require(projection["conditional_overlap_inputs"] is True,"Missing conditional-input declaration.")
    seen=set()
    accepted={pair(j):j for j in ev["junction_evidence"] if j["kind"]=="variant"}
    expected=set()
    for row in projection["projected_pairs"]:
        q=pair(row)
        a,b=set(),set()
        for member in row["members"]:
            p=pair(member)
            require(p in raw and p not in seen,"Raw pair duplicated or fabricated.")
            seen.add(p)
            s,r=strict_support.get(p,set()),added.get(p,set())
            require(member["n_original_strict_read_keys"]==len(s) and
                    member["n_experimental_recovered_read_keys"]==len(r) and
                    member["n_distinct_read_keys"]==len(s|r),"Member support differs.")
            a.update(s)
            b.update(r)
        require(not a&b and row["n_original_strict_read_keys"]==len(a) and
                row["n_experimental_recovered_read_keys"]==len(b) and
                row["n_distinct_read_keys"]==len(a|b),"Projected support differs.")
        require(row["observed_exact_pair"]==(q in strict_support),"Exact observation label differs.")
        require(row["accepted"]==(len(a|b)>=threshold),"Projected threshold differs.")
        if row["accepted"]:
            expected.add(q)
            j=accepted[q]
            require(j["n_distinct_read_keys"]==len(a|b) and
                    j["n_original_strict_read_keys"]==len(a) and
                    j["n_experimental_recovered_read_keys"]==len(b),"Accepted support differs.")
    require(raw==seen and expected==set(accepted),"Projected inventory differs.")


def run_sample(inputs,old,out,sample,manifest):
    m=load(old/"manifest.json")
    require(m["sample"]==sample and m["assembly"]=="Synthetic" and
            m["reference_sha256"]==manifest["reference_sha256"] and
            all(m[k]==v for k,v in manifest["samples"][sample].items()),
            "Input and original result identities differ.")
    require(m["limits"]==asdict(LIMITS) and m["settings"]==asdict(EvidenceSettings()),
            "Original settings differ.")
    require(sha256(old/"discovery.json")==m["discovery_sha256"],"Discovery checksum differs.")
    discovery=load(old/"discovery.json")
    regions=[Region(**r) for r in discovery["plan"]["regions"]]
    result=dict(sample=sample,assembly="Synthetic",schema_version=1,scope=SCOPE,
        reference_sha256=m["reference_sha256"],reads_sha256=m["reads_sha256"],n_reads=m["n_reads"],
        baseline_manifest_sha256=sha256(old/"manifest.json"),limits=asdict(LIMITS),settings=m["settings"],
        port_tolerance_bp=PORT_TOLERANCE,indel_budgets=list(BUDGETS),plans=[],scenarios=[])
    if not regions:
        require(all(r["status"]=="Not_searched_no_discovery_regions" for r in m["scenarios"].values()),
                "Inconsistent empty discovery.")
        result["status"]="Not_searched_no_discovery_regions"
        write_json(out/"manifest.json",result)
        print(sample,result["status"],flush=True)
        return
    baselines={}
    for name in ("strict_0","coherent_20"):
        p=old/(name+".json")
        require(m["scenarios"][name]["status"]=="Searched" and sha256(p)==m["scenarios"][name]["sha256"],
                "Original baseline is missing, failed or changed.")
        baselines[name]=load(p)
    settings=EvidenceSettings(**baselines["strict_0"]["evidence"]["settings"])
    require(settings==EvidenceSettings(),"Unexpected strict settings.")
    capture=OverlapCapture()
    records,regions,provenance=read_bam_evidence_records(old/"aligned.bam",regions,
        confirmed=True,settings=settings,audit=capture)
    args=dict(sample=sample,assembly="Synthetic",settings=settings,**provenance)
    strict=build_graph_from_records(records,regions,**args,audit=capture)
    capture.finish(strict)
    require(equal(strict,build_graph_from_records(records,regions,**args)),"Observer changed exact evidence.")
    require({p:len(keys) for p,keys in capture.support.items()}==exact_inventory(strict),
            "Exact support inventory differs.")
    for name,ev in (("strict_0",strict),("coherent_20",build_graph_from_records(
            records,regions,**args,_experimental_port_tolerance=PORT_TOLERANCE))):
        report=reconstruct_reference_runs(ev["graph"],LIMITS,regions=ev["regions"])
        require(equal(baselines[name],dict(evidence=ev,report=report)),name+" replay differs.")
        independent_reference_check(records,provenance["blocked_keys"],ev,settings)
    print(sample,"strict and coherent baseline replay: PASS",flush=True)
    ref=inputs/"reference.fa"
    groups=capture.query_failures
    ids={k:f"R{i:05d}" for i,k in enumerate(sorted(groups),1)}
    tracks,seq=sequence_masks(provenance["source"],regions,groups,settings,ref,m["reference_sha256"],
        mask_builder=lambda r,a,s,reference,limit:sequence_track(r,a,s,reference))
    result["sequence_validation"]=seq
    result["status"]="Searched"

    def save(name,budget,design,selection,payload):
        p=out/(name+".json")
        write_json(p,payload)
        report=payload["report"]
        result["scenarios"].append(dict(id=name,budget=budget,design=design,selection=selection,
            status="Searched",sha256=sha256(p),circles=report["n_circular_candidates"],
            opens=report["n_open_candidates"],circular_search=report["circular_search"]["status"],
            open_search=report["open_search"]["status"]))
    save("coherent_20",None,"original_coherent_baseline",[],baselines["coherent_20"])
    for budget in BUDGETS:
        summary,observations,_,_=audit_indel_anchors(
            groups,capture.support,regions,settings,ids,tracks,budget)
        components,support,withheld=ambiguity_components(
            observations,capture.support,ids,settings.min_variant_read_keys)
        scenarios,plan=scenario_plan(components,support,capture.support)
        planrec=dict(budget=budget,audit_summary=summary,plan=plan,
            withheld_multi_overlap_read_keys=len(withheld),
            planned_scenario_ids=[f"indel_{budget}_{sc.id}" for sc in scenarios] or
                                 [f"indel_{budget}_no_admission"],
            components=[dict(id=c.id,policy=c.policy,strict_accepted=c.strict_accepted,
                members=[dict(pair=p,eligible=p in c.eligible,
                              n_original_strict_read_keys=len(capture.support.get(p,set())),
                              n_recovered_read_keys=len(support[p])) for p in c.members]) for c in components])
        result["plans"].append(planrec)
        # Preserve the sequence evidence inventory used to construct the plan.
        write_json(out/f"audit_{budget}.json",dict(plan=planrec,observations=observations))
        planrec["audit_sha256"]=sha256(out/f"audit_{budget}.json")
        if not scenarios:
            save(f"indel_{budget}_no_admission",budget,"no_admissible_component",[],
                 baselines["coherent_20"])
        for sc in scenarios:
            name=f"indel_{budget}_{sc.id}"
            chosen=selected_read_pairs(sc,components,support)
            try:
                ev=build_graph_from_records(records,regions,**args,_experimental_recovered=chosen,
                        _experimental_port_tolerance=PORT_TOLERANCE)
                check_joint_projection(ev,capture.support,chosen,settings.min_variant_read_keys)
                independent_reference_check(records,provenance["blocked_keys"],ev,settings)
                require(sum(x["matched_alignment_bases"] for x in ev["segment_depth"])==
                        sum(x["matched_alignment_bases"] for x in strict["segment_depth"]),
                        "Matched-base total changed.")
                report=reconstruct_reference_runs(ev["graph"],LIMITS,regions=ev["regions"])
                save(name,budget,sc.design,sc.selected,dict(evidence=ev,report=report))
            except ValueError as exc:
                result["scenarios"].append(dict(id=name,budget=budget,design=sc.design,
                    selection=sc.selected,status="Failed",message=str(exc)))
        print(sample,"indel",budget,"components",plan["n_active_components"],
              "scenarios",len(scenarios),flush=True)
    require(_same_inputs(provenance["source"]["input_stamps"]),"BAM/BAI changed.")
    write_json(out/"manifest.json",result)


def run(inputs,baseline,out):
    inputs,baseline,out=map(lambda p:Path(p).resolve(),(inputs,baseline,out))
    import pysam
    m=load(inputs/"manifest.json")
    require(m["assembly"]=="Synthetic" and m["schema_version"]==1,"Invalid simulation manifest.")
    require(sha256(inputs/"reference.fa")==m["reference_sha256"],"Original reference differs.")
    require(not out.exists(),"Choose new output directory.")
    ref=inputs/"reference.fa"
    if not Path(str(ref)+".fai").is_file():
        pysam.faidx(str(ref))
    out.parent.mkdir(parents=True,exist_ok=True)
    # Stage until every sample is processed. No incomplete final directory.
    with tempfile.TemporaryDirectory(prefix=".joint_overlap_",dir=out.parent) as temp:
        stage=Path(temp)/"reports"
        stage.mkdir()
        for sample in sorted(m["samples"]):
            sub=stage/sample
            sub.mkdir()
            run_sample(inputs,baseline/sample,sub,sample,m)
        require(not out.exists(),"Output directory appeared during run.")
        stage.rename(out)
    print("Saved conditional scenario reports:",out)


def score(truth,report,tol):
    molecules=truth["molecules"]
    tp=truth_pairs(molecules)
    pp=graph_pairs(report["source_graph"]) if report is not None else []
    row={"junction_"+k:v for k,v in metrics(len(tp),len(pp),len(maximum_matching(
        tp,pp,lambda a,b:pair_matches(a,b,tol)))).items()}
    for circ,prefix,field in ((True,"circle","circular_candidates"),(False,"open","open_candidates")):
        targets=[x for x in molecules if x["circular"]==circ]
        candidates=report[field] if report is not None else []
        runs=[candidate_runs(c,circ) for c in candidates]
        matched=maximum_matching(targets,runs,lambda a,b:traversal_matches(a["fragments"],b,circ,tol))
        row.update({prefix+"_"+k:v for k,v in metrics(len(targets),len(runs),len(matched)).items()})
        row[prefix+"_matched_ids"]=[dict(truth=targets[i]["id"],candidate=candidates[j]["id"]) for i,j in matched]
    return row


def evaluate_sample(truth,path):
    m=load(path/"manifest.json")
    require(all(m[k]==truth[k] for k in ("schema_version","sample","assembly","reference_sha256",
                 "reads_sha256","n_reads")),"Truth identity differs.")
    require(m["limits"]==asdict(LIMITS) and m["settings"]==asdict(EvidenceSettings()) and
            m["port_tolerance_bp"]==PORT_TOLERANCE and m["indel_budgets"]==list(BUDGETS),
            "Experimental settings differ.")
    scenarios=m["scenarios"]
    if m["status"]=="Not_searched_no_discovery_regions":
        require(not scenarios,"Unsearched sample contains scenarios.")
        scenarios=[dict(id="no_discovery",budget=None,design="no_discovery",status=m["status"])]
    else:
        require(m["status"]=="Searched" and scenarios,"Missing scenario inventory.")
        for p in m["plans"]:
            aid=path/f"audit_{p['budget']}.json"
            require(sha256(aid)==p["audit_sha256"],"Audit digest differs.")
        require(len(m["plans"])==len(BUDGETS) and {p["budget"] for p in m["plans"]}==set(BUDGETS),
                "Missing audit budget.")
        require(len({s["id"] for s in scenarios})==len(scenarios),"Duplicate scenario.")
        for p in m["plans"]:
            ids=[s["id"] for s in scenarios if s["budget"]==p["budget"]]
            require(len(ids)==max(1,p["plan"]["n_scenarios"]) and ids==p["planned_scenario_ids"],
                    "Scenario plan incomplete.")
            payload=load(path/f"audit_{p['budget']}.json")
            require(equal(payload["plan"],{k:v for k,v in p.items() if k!="audit_sha256"}),
                    "Saved audit plan differs.")
        require([s["id"] for s in scenarios if s["budget"] is None]==["coherent_20"] and
                all(s["budget"] in (*BUDGETS,None) for s in scenarios),"Baseline or budget differs.")
    for s in scenarios:
        report=None
        if s["status"]=="Searched":
            p=path/(s["id"]+".json")
            require(sha256(p)==s["sha256"],"Scenario bytes differ.")
            payload=load(p)
            ev,report=payload["evidence"],payload["report"]
            require(ev["graph"]==report["source_graph"] and ev["graph"]["sample"]==truth["sample"] and
                    ev["graph"]["assembly"]=="Synthetic","Scenario identity differs.")
            require(equal(report,reconstruct_reference_runs(ev["graph"],LIMITS,regions=ev["regions"])),
                    "Saved search replay differs.")
        else:
            require(s["status"] in ("Failed","Not_searched_no_discovery_regions"),"Unknown scenario status.")
        for tol in TOLERANCES:
            row=dict(sample=truth["sample"],scenario=s["id"],budget=s["budget"],design=s["design"],
                     status=s["status"],tolerance_bp=tol)
            if s["status"]=="Failed":
                row["message"]=s["message"]
            else:
                row.update(score(truth,report,tol))
                row.update(circular_search=report["circular_search"]["status"] if report else s["status"],
                           open_search=report["open_search"]["status"] if report else s["status"])
            yield row


def ranges(rows):
    groups=defaultdict(list)
    for r in rows:
        if r["tolerance_bp"]==TOLERANCES[0]:
            groups[r["sample"],r["budget"]].append(r)
    result=[]
    for (sample,budget),rs in groups.items():
        ok=[r for r in rs if r["status"]!="Failed"]
        row=dict(sample=sample,budget="baseline_or_no_discovery" if budget is None else budget,
            scenarios=len(rs),failed=len(rs)-len(ok),not_searched=sum(r["status"]!="Searched" for r in ok),
            truncated=sum(any(r[k] not in ("Complete_within_declared_bounds","Not_searched_no_discovery_regions")
                          for k in ("circular_search","open_search")) for r in ok))
        for prefix in ("junction","circle","open"):
            vals=[r[prefix+"_matched"] for r in ok]
            pred=[r[prefix+"_predicted"] for r in ok]
            row.update({prefix+"_truth":ok[0][prefix+"_truth"] if ok else None,
                        prefix+"_matched_min":min(vals) if vals else None,
                        prefix+"_matched_max":max(vals) if vals else None,
                        prefix+"_predicted_min":min(pred) if pred else None,
                        prefix+"_predicted_max":max(pred) if pred else None})
        for prefix in ("junction","circle","open"):
            n=row[prefix+"_truth"]
            row[prefix+"_complete_scenarios"] = (sum(r[prefix+"_matched"]==n for r in ok)
                                                   if n else None)
        row["zero_circular_scenarios"]=sum(r["circle_predicted"]==0 for r in ok)
        result.append(row)
    return result


def tsv(path,rows):
    fields=list(dict.fromkeys(k for r in rows for k in r if not k.endswith("_matched_ids")))
    with path.open("x",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter="\t",extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def evaluate(truth,results,out):
    truth,results,out=map(Path,(truth,results,out))
    require(not out.exists(),"Choose a new evaluation directory.")
    rows=[]
    for p in sorted(results.iterdir()):
        if p.is_dir():
            rows.extend(evaluate_sample(load(truth/(p.name+".json")),p))
    require(bool(rows),"No scenario reports.")
    out.mkdir(parents=True,exist_ok=False)
    tsv(out/"all_scenarios.tsv",rows)
    summary=ranges(rows)
    tsv(out/"ranges_10bp.tsv",summary)
    write_json(out/"evaluation.json",dict(scope=SCOPE,rows=rows,ranges=summary))
    print("Saved:",out/"ranges_10bp.tsv")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="command",required=True)
    a=sub.add_parser("run")
    a.add_argument("--inputs",required=True,type=Path)
    a.add_argument("--baseline",required=True,type=Path)
    a.add_argument("--out",required=True,type=Path)
    b=sub.add_parser("evaluate")
    b.add_argument("--truth",required=True,type=Path)
    b.add_argument("--results",required=True,type=Path)
    b.add_argument("--out",required=True,type=Path)
    v=p.parse_args()
    if v.command=="run":
        run(v.inputs,v.baseline,v.out)
    else:
        evaluate(v.truth,v.results,v.out)


if __name__=="__main__":
    main()
