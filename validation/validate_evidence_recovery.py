"""Audit where observed read chains are lost, replaying the saved regional BAM graph.

Accept a dosage or breakpoint validation ZIP containing an original exact report.
Fetch the declared regions once, replay existing exact and clustered settings,
and verify that enabling the aggregate observer changes no evidence outputs.
No genome-wide scan, realignment, threshold relaxation or biological validation.
"""
from __future__ import annotations

import argparse
import csv
from dataclasses import replace
import hashlib
import json
from pathlib import Path
import zipfile

from genomeloom.analysis_job import _same_inputs
from genomeloom.bam_reconstruction import (
    Region,EvidenceSettings,read_bam_evidence_records,build_graph_from_records,reconstruct_regional_evidence,
)
from genomeloom.evidence_recovery import RecoveryAudit
from genomeloom.reconstruction_engine import SearchLimits
from validation.validate_breakpoint_clustering import exact_inventory

MAX_REPORT_BYTES=16*1024**2
MAX_TOLERANCES=6


def check(ok,message):
    if not ok:
        raise ValueError(message)


def load_report(bundle,name):
    with zipfile.ZipFile(bundle) as z:
        matches=[i for i in z.infolist() if i.filename==name]
        check(len(matches)==1 and matches[0].file_size<=MAX_REPORT_BYTES,
              "Missing, duplicate or oversized archive report: "+name)
        return json.loads(z.read(matches[0]))


def report_equal(current,prior):
    check({k:v for k,v in current["bam_evidence"].items() if k!="source"}==
          {k:v for k,v in prior["bam_evidence"].items() if k!="source"},
          "Saved regional evidence differs (excluding mount-specific source stamps).")
    check(all(prior.get(k)==v for k,v in current.items() if k!="bam_evidence"),
          "Saved graph or candidate replay differs.")


def validate(bam,bundle,out,tolerances=(0,2,5,10,20)):
    out=Path(out)
    check(not out.exists(),"Choose a new output directory.")
    tolerances=(0,)+tuple(t for t in sorted(set(tolerances)) if t!=0)
    check(len(tolerances)<=MAX_TOLERANCES,"Too many tolerance scenarios.")
    with zipfile.ZipFile(bundle) as z:
        names=z.namelist()
    choices=[n for n in ("exact_reconstruction.json","report_0bp.json") if n in names]
    check(len(choices)==1,"Supply a dosage or breakpoint ZIP containing one exact baseline report.")
    prior=load_report(bundle,choices[0])
    ev0=prior["bam_evidence"]
    settings=EvidenceSettings(**ev0["settings"])
    check(settings.breakpoint_tolerance_bp==0,"Original 0 bp exact-mode report required.")
    for t in tolerances:
        replace(settings,breakpoint_tolerance_bp=t).validate()
    graph=prior["source_graph"]
    limits=SearchLimits(**prior["limits"])
    raw=RecoveryAudit()
    print(f"Sample: {graph['sample']} | fetching the original declared regions once…",flush=True)
    records,regions,provenance=read_bam_evidence_records(
        bam,[Region(**r) for r in ev0["regions"]],confirmed=True,settings=settings,audit=raw)
    check(provenance["source"]["bam_header_sha256"]==ev0["source"]["bam_header_sha256"],
          "BAM header differs from the original report.")
    original=exact_inventory(ev0)
    reports=[]
    summaries=[]
    for t in tolerances:
        check(_same_inputs(provenance["source"]["input_stamps"]),"BAM/BAI changed after fetch.")
        current=replace(settings,breakpoint_tolerance_bp=t)
        args=dict(sample=graph["sample"],assembly=graph["assembly"],settings=current,**provenance)
        observer=raw.fork()
        ev=build_graph_from_records(records,regions,**args,audit=observer)
        plain=build_graph_from_records(records,regions,**args)
        check(ev==plain,"Aggregate observer changed the regional evidence output.")
        audit=observer.finish(ev)
        report=reconstruct_regional_evidence(ev,limits)
        if t==0:
            report_equal(report,prior)
            saved=True
        else:
            c=ev["breakpoint_clustering"]["clusters"]
            members=[m for row in c for m in row["members"]]
            inv={tuple(sorted((tuple(m["boundary_a"]),tuple(m["boundary_b"])))):m["n_distinct_read_keys"]
                 for m in members}
            check(len(members)==len(inv) and inv==original,"Original exact variant support inventory changed.")
            check(all(max(row["endpoint_spans_bp"])<=t and
                      max(m["n_distinct_read_keys"] for m in row["members"])<=row["n_distinct_read_keys"]<=
                      sum(m["n_distinct_read_keys"] for m in row["members"]) and
                      row["accepted"]==(row["n_distinct_read_keys"]>=current.min_variant_read_keys)
                      for row in c),"Cluster spans or support threshold differ.")
            saved=f"report_{t}bp.json" in names
            if saved:
                report_equal(report,load_report(bundle,f"report_{t}bp.json"))
        audit.update(tolerance_bp=t,graph_sha256=report["graph_sha256"],source=provenance["source"],
                     original_exact_graph_sha256=prior["graph_sha256"],saved_scenario_replayed=saved,
                     observer_invariance="Passed",search=report["search"],n_candidates=report["n_candidates"])
        check(json.loads(json.dumps(audit,allow_nan=False))==audit,"Audit JSON roundtrip differs.")
        f=audit["funnel_read_keys"]
        summary=dict(sample=graph["sample"],tolerance_bp=t,**f,
                     n_distinct_chains=audit["n_distinct_chains"],
                     n_distinct_multi_variant_chains=audit["n_distinct_multi_variant_chains"],
                     n_candidates=report["n_candidates"],saved_scenario_replayed=saved)
        if t==0:
            print("  Saved exact evidence + candidate replay and observer invariance — PASS")
            print("  Raw three-plus disposition:",audit["fetched_three_plus_first_group_status"])
            print("  Missing SA hints:",audit["missing_SA_hints"])
            print("  First query-order/gap failures:",audit["first_query_order_or_gap_failures"])
        print(f"  {t} bp | eligible 3+: {f['eligible_three_plus']} | linked 3+: {f['linked_three_plus']} | "
              f"local 2+: {f['two_plus_local_variant_observations']} | accepted 2+: {f['two_plus_accepted_variant_observations']} | "
              f"consecutive: {f['two_plus_consecutive_accepted_variants']} | retained multi-variant: {f['retained_multi_variant_chain']}")
        print("    Bridges:",{k:v["attempts"] for k,v in audit["bridge_attempts"].items()},
              "| saved replay:", "PASS" if saved else "not supplied")
        reports.append(audit)
        summaries.append(summary)
    check(_same_inputs(provenance["source"]["input_stamps"]),"BAM/BAI changed during the audit.")
    out.mkdir(parents=True,exist_ok=False)
    for audit in reports:
        (out/f"audit_{audit['tolerance_bp']}bp.json").write_text(json.dumps(audit,indent=2,allow_nan=False)+"\n")
    with (out/"summary.tsv").open("x",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(summaries[0]),delimiter="\t")
        writer.writeheader()
        writer.writerows(summaries)
    digest=hashlib.sha256()
    with Path(bundle).open("rb") as stream:
        for chunk in iter(lambda:stream.read(1024**2),b""):
            digest.update(chunk)
    (out/"manifest.json").write_text(json.dumps(dict(bundle=Path(bundle).name,bundle_sha256=digest.hexdigest(),
        source=provenance["source"],tolerances=list(tolerances),sample=graph["sample"],
        scope=reports[0]["scope"]),indent=2,allow_nan=False)+"\n")
    print("ALL EVIDENCE RECOVERY AUDIT CHECKS PASSED")
    print("Scope: aggregate existing-evidence attrition and replay only; no new evidence rules or biological validation.")
    print("Output:",out)
    return reports


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bam",type=Path,required=True)
    p.add_argument("--bundle",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--tolerances",type=int,nargs="+",default=[0,2,5,10,20])
    p.add_argument("--confirm-bam",action="store_true",required=True)
    a=p.parse_args()
    validate(a.bam,a.bundle,a.out,a.tolerances)
