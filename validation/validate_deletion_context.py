"""Replay exact graph and internal CIGAR report; assess local deletion context.

All actual records are fetched once. Compare bounded endpoint grouping scenarios
and separate deletion from continuous reference-spanning support. No graph changes.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import zipfile

from genomeloom.analysis_job import _same_inputs
from genomeloom.bam_reconstruction import (
    Region,EvidenceSettings,read_bam_evidence_records,
    build_graph_from_records,reconstruct_regional_evidence,
)
from genomeloom.cigar_event_evidence import audit_cigar_events
from genomeloom.deletion_context import DeletionContextObserver
from genomeloom.reconstruction_engine import SearchLimits
from validation.validate_evidence_recovery import check,load_report,report_equal
from validation.validate_cigar_event_evidence import _sha

MAX_CIGAR_REPORT_BYTES=32*1024**2
MAX_SCENARIOS=6
GROUP_COLUMNS=(
    "group_id","chrom","representative_event_id","representative_start0","representative_end0",
    "left_min0","left_max0","right_min0","right_max0","reference_envelope_start0","reference_envelope_end0",
    "n_exact_members","n_sum_member_read_key_counts","n_deletion_read_keys",
    "meets_channel_support_threshold","reference_assessment","n_reference_spanning_read_keys",
    "n_deletion_only_read_keys","n_reference_only_read_keys","n_both_read_keys",
    "n_directionally_informative_read_keys","conditional_deletion_only_fraction",
    "deletion_only_meets_channel_threshold","members","compatible_split_pairs",
)


def validate(bam,bundle,cigar_report,out,tolerances=(0,2,5,10,20)):
    out=Path(out)
    check(not out.exists(),"Choose a new output directory.")
    tolerances=(0,)+tuple(t for t in sorted(set(tolerances)) if t!=0)
    check(len(tolerances)<=MAX_SCENARIOS and all(type(t) is int and 0<=t<=100 for t in tolerances),
          "Choose at most six tolerances in [0,100].")
    cigar_report=Path(cigar_report)
    check(cigar_report.stat().st_size<=MAX_CIGAR_REPORT_BYTES,"CIGAR report too large.")
    raw=cigar_report.read_bytes()
    check(len(raw)<=MAX_CIGAR_REPORT_BYTES,"CIGAR report too large.")
    import hashlib
    cigar_digest=hashlib.sha256(raw).hexdigest()
    saved=json.loads(raw)
    bundle_digest=_sha(bundle)
    with zipfile.ZipFile(bundle) as z:
        names=z.namelist()
    choices=[n for n in ("exact_reconstruction.json","report_0bp.json") if n in names]
    check(len(choices)==1,"Supply a dosage or breakpoint ZIP containing one exact baseline report.")
    prior=load_report(bundle,choices[0])
    ev0=prior["bam_evidence"]
    settings=EvidenceSettings(**ev0["settings"])
    settings.validate()
    check(settings.breakpoint_tolerance_bp==0,"Original 0 bp exact-mode report required.")
    g=prior["source_graph"]
    limits=SearchLimits(**prior["limits"])
    check(saved["original_graph_sha256"]==prior["graph_sha256"] and
          saved["baseline_archive_sha256"]==bundle_digest,
          "CIGAR report refers to a different baseline.")
    print(f"Sample: {g['sample']} | fetching the original declared regions once…",flush=True)
    records,regions,provenance=read_bam_evidence_records(
        bam,[Region(**r) for r in ev0["regions"]],confirmed=True,settings=settings)
    source=provenance["source"]
    check(source["bam_header_sha256"]==ev0["source"]["bam_header_sha256"]==
          saved["source"]["bam_header_sha256"],"BAM header differs from the original report.")
    args=dict(sample=g["sample"],assembly=g["assembly"],settings=settings)
    ev=build_graph_from_records(records,regions,**args,**provenance)
    report_equal(reconstruct_regional_evidence(ev,limits),prior)
    print("Saved exact graph and candidate replay — PASS",flush=True)
    observer=DeletionContextObserver()
    audit=audit_cigar_events(records,regions,**args,min_event_bp=saved["min_event_bp"],
        blocked_keys=provenance["blocked_keys"],split_evidence=ev,observer=observer)
    check(all(saved.get(k)==v for k,v in audit.items()),"Saved exact CIGAR evidence replay differs.")
    observer.reconcile(audit)
    print("Saved exact CIGAR event and same-record pattern replay — PASS",flush=True)
    reports=[]
    summaries=[]
    for t in tolerances:
        result=observer.evaluate(audit,t,split_evidence=ev)
        result.update(original_graph_sha256=prior["graph_sha256"],
                      source=source,baseline_archive_sha256=bundle_digest,
                      original_cigar_report_sha256=cigar_digest,
                      graph_replay="Passed",exact_cigar_replay="Passed")
        check(json.loads(json.dumps(result,allow_nan=False))==result,"Context JSON roundtrip differs.")
        summaries.append(dict(sample=g["sample"],tolerance_bp=t,
                              unchanged_candidate_count=prior["n_candidates"],**result["summary"]))
        reports.append(result)
        print(f"{t} bp | {result['summary']['grouped_deletion_pairs']} groups | "
              f"{result['summary']['recurrent_groups']} recurrent | "
              f"{result['summary']['recurrent_groups_with_multiple_exact_members']} recurrent grouped | "
              f"{result['summary']['recurrent_groups_with_both_read_keys']} recurrent mixed-support | "
              f"{result['summary']['recurrent_groups_deletion_only_meets_threshold']} deletion-only threshold",flush=True)
    check(build_graph_from_records(records,regions,**args,**provenance)==ev,
          "Deletion context observer changed graph evidence.")
    check(_same_inputs(source["input_stamps"]),"BAM/BAI changed during the audit.")
    check(_sha(bundle)==bundle_digest and _sha(cigar_report)==cigar_digest,
          "Saved report input changed during audit.")
    out.mkdir(parents=True,exist_ok=False)
    for result in reports:
        t=result["tolerance_bp"]
        (out/f"context_{t}bp.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
        with (out/f"groups_{t}bp.tsv").open("x",newline="") as stream:
            writer=csv.DictWriter(stream,fieldnames=GROUP_COLUMNS,delimiter="\t")
            writer.writeheader()
            for row in result["groups"]:
                writer.writerow({k:json.dumps(v,separators=(",",":")) if isinstance(v,list) else v
                                 for k,v in row.items()})
    with (out/"summary.tsv").open("x",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(summaries[0]),delimiter="\t")
        writer.writeheader()
        writer.writerows(summaries)
    print("ALL DELETION CONTEXT REPLAY CHECKS PASSED")
    print("Scope: geometric grouping and local alignment read-key partition only; no graph augmentation or biological validation.")
    print("Output:",out)
    return reports


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bam",type=Path,required=True)
    p.add_argument("--bundle",type=Path,required=True)
    p.add_argument("--cigar-report",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--tolerances",type=int,nargs="+",default=[0,2,5,10,20])
    p.add_argument("--confirm-bam",action="store_true",required=True)
    a=p.parse_args()
    validate(a.bam,a.bundle,a.cigar_report,a.out,a.tolerances)
