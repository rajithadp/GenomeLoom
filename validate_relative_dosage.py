"""Live primary-depth measurement on a saved exact-mode graph.

Replay exact regional evidence, scan a fresh compatible autosomal depth
baseline, independently audit primary matched bases per segment, and replay
conditional relative ceilings. This is not biological/CN truth validation.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import zipfile

from genomeloom.analysis_job import _same_inputs
from genomeloom.automatic_discovery import discover_bam,MIN_MAPQ,EXCLUDED_FLAGS
from genomeloom.bam_reconstruction import (
    Region,EvidenceSettings,reconstruct_bam_regions,
)
from genomeloom.reconstruction_engine import SearchLimits
from genomeloom.relative_dosage import measure_primary_segment_counts,relative_dosage_from_counts
from genomeloom.topology_competition import compare_topologies

MAX_REPORT_BYTES=16*1024**2


def _check(ok,message):
    if not ok:
        raise ValueError(message)


def direct_primary_counts(graph,source):
    """Independent fetch/CIGAR clipping audit of the bedcov primitive."""
    import pysam
    stamps=source["input_stamps"]
    _check(_same_inputs(stamps),"BAM/BAI changed before direct audit.")
    counts={}
    scanned=0
    with pysam.AlignmentFile(stamps["bam"]["path"],"rb",
                             index_filename=stamps["bai"]["path"],require_index=True) as f:
        for s in graph["segments"]:
            lo,hi=s["start0"],s["end0"]
            total=0
            for r in f.fetch(s["chrom"],lo,hi):
                scanned+=1
                _check(scanned<=5_000_000,"Direct audit record budget exceeded.")
                if r.flag & EXCLUDED_FLAGS or r.mapping_quality<MIN_MAPQ:
                    continue
                pos=r.reference_start
                for op,n in r.cigartuples or ():
                    if op in (0,7,8):
                        total+=max(0,min(hi,pos+n)-max(lo,pos))
                        pos+=n
                    elif op in (2,3):
                        pos+=n
                    elif op not in (1,4,5,6):
                        raise ValueError("Unsupported CIGAR operation in direct primary audit.")
            counts[s["id"]]=total
    _check(_same_inputs(stamps),"BAM/BAI changed during direct audit.")
    return counts


def validate(bam,bundle,out):
    out=Path(out)
    _check(not out.exists(),"Choose a new output directory.")
    with zipfile.ZipFile(bundle) as z:
        info=z.getinfo("report_0bp.json")
        _check(info.file_size<=MAX_REPORT_BYTES,"Baseline JSON exceeds validation size limit.")
        old=json.loads(z.read(info))
    ev=old["bam_evidence"]
    _check(ev["settings"].get("breakpoint_tolerance_bp",0)==0,"Exact-mode baseline required.")
    g=old["source_graph"]
    sample,assembly=g["sample"],g["assembly"]
    settings=EvidenceSettings(**ev["settings"])
    print("Replaying the exact regional graph…",flush=True)
    report=reconstruct_bam_regions(bam,[Region(**r) for r in ev["regions"]],sample=sample,
                                   assembly=assembly,confirmed=True,settings=settings,
                                   limits=SearchLimits(**old["limits"]))
    current=report["bam_evidence"]
    _check(current["source"]["bam_header_sha256"]==ev["source"]["bam_header_sha256"],
           "BAM header differs from the saved exact report.")
    _check({k:v for k,v in current.items() if k!="source"}=={k:v for k,v in ev.items() if k!="source"},
           "Exact regional evidence differs from the saved report.")
    for k,v in report.items():
        if k!="bam_evidence":
            _check(old[k]==v,"Exact circular report differs: "+k)
    print("Exact regional evidence and candidate replay: PASS",flush=True)
    print("Measuring a fresh autosomal primary-depth baseline…",flush=True)
    def progress(done,total,chrom):
        print(f"Depth scan: {chrom} ({done+1}/{total})" if chrom else "Depth scan complete",flush=True)
    discovery=discover_bam(bam,sample=sample,assembly=assembly,confirmed=True,progress=progress)
    measurement=measure_primary_segment_counts(report,discovery)
    audit=direct_primary_counts(g,measurement["source"])
    _check(audit==measurement["matched_alignment_bases"],"Direct primary CIGAR counts differ from bedcov.")
    print("Every matched-filter segment depth equals direct BAM replay: PASS",flush=True)
    dosage=relative_dosage_from_counts(report,discovery,measurement)
    rows={r["segment_id"]:r for r in dosage["segment_depth"]}
    baseline=discovery["median_primary_depth"]
    for s in g["segments"]:
        d=audit[s["id"]]/(s["end0"]-s["start0"])
        row=rows[s["id"]]
        _check(row["mean_primary_depth"]==d,"Independent segment depth arithmetic differs.")
        ratio=d/baseline if baseline>0 and s["chrom"] in discovery["autosome_lengths"] else None
        _check(row["relative_depth"]==ratio,"Independent relative depth arithmetic differs.")
    topology=compare_topologies(report)
    paths={("Circular",c["id"]):c for c in report["candidates"]}
    paths.update({("Open",c["id"]):c for c in topology["open_candidates"]})
    _check(len(dosage["candidate_dosage"])==len(paths) and
           {(x["topology"],x["candidate_id"]) for x in dosage["candidate_dosage"]}==set(paths),
           "Candidate dosage inventory differs.")
    for x in dosage["candidate_dosage"]:
        path=paths[x["topology"],x["candidate_id"]]
        terms={}
        missing={}
        for sid,n in path["segment_multiplicities"].items():
            row=rows[sid]
            if row["capacity_status"]=="Assessed":
                terms[sid]=row["relative_depth"]/n
            else:
                missing[sid]=row["capacity_status"]
        _check({v["segment_id"]:v["relative_depth_per_occurrence"] for v in x["assessed_segments"]}==terms and
               {v["segment_id"]:v["reason"] for v in x["unassessed_segments"]}==missing,
               "Assessed and missing segment inventory differs.")
        _check({v["segment_id"]:v["occurrences"] for v in x["assessed_segments"]+x["unassessed_segments"]}==
               path["segment_multiplicities"],"Candidate multiplicity replay differs.")
        ceiling=min(terms.values(),default=None)
        _check(x["conditional_relative_ceiling"]==ceiling and
               set(x["limiting_segments"])=={sid for sid,value in terms.items() if value==ceiling},
               "Conditional ceiling or limiting segment differs.")
    _check(json.loads(json.dumps(dosage,allow_nan=False))==dosage,"JSON roundtrip differs.")
    out.mkdir(parents=True,exist_ok=False)
    for name,obj in [("discovery.json",discovery),("exact_reconstruction.json",report),
                     ("primary_measurement.json",measurement),("relative_dosage.json",dosage)]:
        (out/name).write_text(json.dumps(obj,indent=2,allow_nan=False))
    print("Relative depth and conditional model ceilings: PASS")
    print(f"Sample: {sample} | median primary depth: {baseline:.6g}")
    print(f"Segments: {len(rows)} | candidate dosage records: {len(dosage['candidate_dosage'])}")
    for x in dosage["candidate_dosage"]:
        if x["topology"]=="Circular":
            print(x["candidate_id"],x["traversal_length_bp"],"bp | conditional relative ceiling:",
                  x["conditional_relative_ceiling"],"|",x["capacity_status"])
    print("ALL LIVE RELATIVE DOSAGE VALIDATION CHECKS PASSED")
    print("Scope: matched-filter depth, source replay and arithmetic only; no absolute CN or physical topology validation.")
    print("Output:",out)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bam",type=Path,required=True)
    p.add_argument("--bundle",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--confirm-bam",action="store_true",required=True)
    a=p.parse_args()
    validate(a.bam,a.bundle,a.out)
