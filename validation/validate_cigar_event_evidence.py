"""Replay a saved exact BAM graph, then inventory internal CIGAR I/D separately.

Only the original declared regions are fetched once. Existing graph/candidates,
thresholds and dosage models are unchanged. No biological validation.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
import zipfile

from genomeloom.analysis_job import _same_inputs
from genomeloom.bam_reconstruction import (
    Region,EvidenceSettings,read_bam_evidence_records,
    build_graph_from_records,reconstruct_regional_evidence,
)
from genomeloom.cigar_event_evidence import audit_cigar_events
from genomeloom.reconstruction_engine import SearchLimits
from validation.validate_evidence_recovery import check,load_report,report_equal

EVENT_COLUMNS=(
    "event_id","kind","chrom","start0","end0","length_bp","boundary_a","boundary_b",
    "n_record_observations","n_distinct_read_keys","n_primary_read_keys",
    "n_supplementary_read_keys","n_read_keys_with_strict_split_ineligible_record",
    "meets_channel_support_threshold","exact_split_status","exact_split_read_key_support",
)


def _sha(path):
    digest=hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda:stream.read(1024**2),b""):
            digest.update(chunk)
    return digest.hexdigest()


def validate(bam,bundle,out,min_event_bp=None):
    out=Path(out)
    check(not out.exists(),"Choose a new output directory.")
    digest=_sha(bundle)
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
    print(f"Sample: {g['sample']} | fetching the original declared regions once…",flush=True)
    records,regions,provenance=read_bam_evidence_records(
        bam,[Region(**r) for r in ev0["regions"]],confirmed=True,settings=settings)
    source=provenance["source"]
    check(source["bam_header_sha256"]==ev0["source"]["bam_header_sha256"],
          "BAM header differs from the original report.")
    args=dict(sample=g["sample"],assembly=g["assembly"],settings=settings)
    ev=build_graph_from_records(records,regions,**args,**provenance)
    report_equal(reconstruct_regional_evidence(ev,limits),prior)
    print("Saved exact regional evidence and candidate replay — PASS",flush=True)
    result=audit_cigar_events(records,regions,**args,min_event_bp=min_event_bp,
        blocked_keys=provenance["blocked_keys"],split_evidence=ev)
    check(build_graph_from_records(records,regions,**args,**provenance)==ev,
          "CIGAR audit changed the input record or graph evidence.")
    check(_same_inputs(source["input_stamps"]),"BAM/BAI changed during the audit.")
    check(_sha(bundle)==digest,"Baseline archive changed during the audit.")
    result.update(source=source,original_graph_sha256=prior["graph_sha256"],
        original_candidate_count=prior["n_candidates"],baseline_archive_sha256=digest,
        original_graph_replay="Passed",graph_invariance="Passed")
    check(json.loads(json.dumps(result,allow_nan=False))==result,"Audit JSON roundtrip differs.")
    summary=dict(sample=g["sample"],min_event_bp=result["min_event_bp"],
                 min_aligned_anchor_bp=result["min_aligned_anchor_bp"],
                 unchanged_candidate_count=prior["n_candidates"],**result["summary"])
    out.mkdir(parents=True,exist_ok=False)
    (out/"cigar_event_evidence.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    with (out/"events.tsv").open("x",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=EVENT_COLUMNS,delimiter="\t")
        writer.writeheader()
        for row in result["events"]:
            writer.writerow({k:json.dumps(v,separators=(",",":")) if isinstance(v,list) else v
                             for k,v in row.items()})
    with (out/"summary.tsv").open("x",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(summary),delimiter="\t")
        writer.writeheader()
        writer.writerow(summary)
    print("CIGAR event disposition, support and unchanged graph checks — PASS")
    print("Summary:",json.dumps(summary,indent=2))
    print("ALL INTERNAL CIGAR EVIDENCE AUDIT CHECKS PASSED")
    print("Scope: observed alignment events only; no graph augmentation, somatic calls or biological validation.")
    print("Output:",out)
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bam",type=Path,required=True)
    p.add_argument("--bundle",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--min-event-bp",type=int,default=None,
                   help="Default: original maximum internal indel + 1.")
    p.add_argument("--confirm-bam",action="store_true",required=True)
    a=p.parse_args()
    validate(a.bam,a.bundle,a.out,a.min_event_bp)
