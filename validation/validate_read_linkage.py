"""Audit ordered deletion/split read linkage with no new graph or alignment.

Replay the original graph, exact CIGAR report and saved context scenarios
from the same regional BAM snapshot. Input archives may be mounted read-only.
"""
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
from genomeloom.read_linkage import ReadLinkageObserver
from genomeloom.reconstruction_engine import SearchLimits
from validation.validate_cigar_event_evidence import _sha
from validation.validate_evidence_recovery import check,load_report,report_equal

MAX_ARCHIVE_JSON=32*1024**2


def member_bytes(path,name):
    with zipfile.ZipFile(path) as z:
        matches=[i for i in z.infolist() if i.filename==name]
        check(len(matches)==1 and matches[0].file_size<=MAX_ARCHIVE_JSON,
              "Missing, duplicate or oversized member: "+name)
        with z.open(matches[0]) as stream:
            data=stream.read(MAX_ARCHIVE_JSON+1)
        check(len(data)<=MAX_ARCHIVE_JSON,"Oversized report.")
        return data


def write_rows(path,rows,columns):
    with path.open("x",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=columns,delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({k:json.dumps(v,separators=(",",":")) if isinstance(v,(list,dict)) else v
                             for k,v in row.items()})


def validate(bam,bundle,cigar_bundle,context_bundle,out,tolerances=(0,2,5,10,20)):
    out=Path(out)
    check(not out.exists(),"Choose a new output directory.")
    tolerances=sorted(set(tolerances))
    check(1<=len(tolerances)<=6 and all(type(t) is int and 0<=t<=100 for t in tolerances),
          "Choose up to six saved tolerances in [0,100].")
    hashes={str(p):_sha(p) for p in (bundle,cigar_bundle,context_bundle)}
    with zipfile.ZipFile(bundle) as z:
        choices=[n for n in ("exact_reconstruction.json","report_0bp.json") if n in z.namelist()]
    check(len(choices)==1,"Supply the original exact baseline archive.")
    prior=load_report(bundle,choices[0])
    ev0=prior["bam_evidence"]
    g=prior["source_graph"]
    sample=g["sample"]
    settings=EvidenceSettings(**ev0["settings"])
    settings.validate()
    check(settings.breakpoint_tolerance_bp==0,"Exact original split baseline required.")
    raw=member_bytes(cigar_bundle,sample+"/cigar_event_evidence.json")
    saved=json.loads(raw)
    digest=hashlib.sha256(raw).hexdigest()
    check(saved["original_graph_sha256"]==prior["graph_sha256"] and
          saved["baseline_archive_sha256"]==hashes[str(bundle)],"CIGAR baseline mismatch.")
    contexts={}
    for t in tolerances:
        ctx=json.loads(member_bytes(context_bundle,f"{sample}/context_{t}bp.json"))
        check(ctx["original_graph_sha256"]==prior["graph_sha256"] and
              ctx["baseline_archive_sha256"]==hashes[str(bundle)] and
              ctx["original_cigar_report_sha256"]==digest and
              ctx["tolerance_bp"]==t,"Context source or tolerance mismatch.")
        contexts[t]=ctx
    observer=ReadLinkageObserver()
    print(f"Sample: {sample} | fetching original regions once…",flush=True)
    records,regions,provenance=read_bam_evidence_records(
        bam,[Region(**r) for r in ev0["regions"]],confirmed=True,settings=settings,
        metadata_observer=observer)
    source=provenance["source"]
    check(all(source["bam_header_sha256"]==r["source"]["bam_header_sha256"]
              for r in (ev0,saved,*contexts.values())),"BAM header differs.")
    args=dict(sample=sample,assembly=g["assembly"],settings=settings)
    ev=build_graph_from_records(records,regions,**args,**provenance)
    report_equal(reconstruct_regional_evidence(ev,SearchLimits(**prior["limits"])),prior)
    audit=audit_cigar_events(records,regions,**args,min_event_bp=saved["min_event_bp"],
        blocked_keys=provenance["blocked_keys"],split_evidence=ev,observer=observer)
    check(all(saved.get(k)==v for k,v in audit.items()),"CIGAR event or pattern replay differs.")
    observer.reconcile(audit)
    print("Original exact graph, candidates and CIGAR replay — PASS",flush=True)
    reports=[]
    summaries=[]
    for t,ctx in contexts.items():
        result=observer.evaluate_linkage(audit,ctx,split_evidence=ev)
        result.update(original_graph_sha256=prior["graph_sha256"],
            baseline_archive_sha256=hashes[str(bundle)],original_cigar_report_sha256=digest,
            context_archive_sha256=hashes[str(context_bundle)],source=source,
            graph_replay="Passed",exact_cigar_replay="Passed",context_replay="Passed",
            strict_split_support_replay="Passed",unchanged_candidate_count=prior["n_candidates"])
        check(json.loads(json.dumps(result,allow_nan=False))==result,"JSON replay failed.")
        reports.append(result)
        row=dict(sample=sample,tolerance_bp=t,unchanged_candidate_count=prior["n_candidates"],
                 **result["summary"])
        summaries.append(row)
        print(f"{t} bp | {row['recurrent_deletion_groups']} recurrent groups | "
              f"{row['recurrent_deletion_read_keys_linked']} linked deletion read keys | "
              f"{row['recurrent_deletion_read_keys_with_local_split']} mixed local split read keys | "
              f"{row['recurrent_deletion_read_keys_with_baseline_accepted_split']} baseline-accepted | "
              f"{row['mixed_ordered_patterns']} ordered patterns",flush=True)
    check(build_graph_from_records(records,regions,**args,**provenance)==ev,
          "Observer changed original graph.")
    check(_same_inputs(source["input_stamps"]),"BAM/BAI changed.")
    check(all(_sha(p)==digest for p,digest in hashes.items()),"Input archive changed.")
    out.mkdir(parents=True,exist_ok=False)
    for result in reports:
        t=result["tolerance_bp"]
        (out/f"linkage_{t}bp.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
        write_rows(out/f"groups_{t}bp.tsv",result["groups"],
            ["group_id","chrom","representative_start0","representative_end0",
             "n_deletion_read_keys","n_deletion_only_read_keys","n_mixed_read_keys",
             "n_mixed_accepted_split_read_keys","disposition"])
        write_rows(out/f"associations_{t}bp.tsv",result["associations"],
            ["group_id","boundary_a","boundary_b","baseline_status","n_distinct_read_keys",
             "n_deletion_before_split","n_split_before_deletion","n_both_orders"])
        write_rows(out/f"split_pairs_{t}bp.tsv",result["split_pairs"],
            ["boundary_a","boundary_b","baseline_status","n_strict_split_read_keys",
             "n_deletion_aware_split_read_keys","n_added_split_read_keys",
             "n_exact_cigar_deletion_read_keys","n_split_and_exact_cigar_read_keys",
             "n_exact_union_read_keys","exact_union_meets_original_threshold"])
    write_rows(out/"summary.tsv",summaries,list(summaries[0]))
    print("ALL READ LINKAGE REPLAY CHECKS PASSED")
    print("Scope: experimental ordered alignment observations only. No graph change or physical classification.")
    print("Output:",out)
    return reports


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("bam","bundle","cigar-bundle","context-bundle","out"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--tolerances",type=int,nargs="+",default=[0,2,5,10,20])
    p.add_argument("--confirm-bam",action="store_true",required=True)
    a=p.parse_args()
    validate(a.bam,a.bundle,a.cigar_bundle,a.context_bundle,a.out,a.tolerances)
