"""Replay a saved exact-mode regional/automatic report on its BAM once,
then compare experimental breakpoint tolerances on the SAME observed records.

No genome-wide depth scan or alignment. The baseline report is unchanged.
This assesses geometric sensitivity, not biological truth or classification.
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
from dataclasses import replace
import json
from pathlib import Path

from genomeloom.analysis_job import _same_inputs
from genomeloom.bam_reconstruction import (
    Region, EvidenceSettings, read_bam_evidence_records, build_graph_from_records,
    reconstruct_regional_evidence,
)
from genomeloom.reconstruction_engine import SearchLimits


def exact_inventory(ev):
    def key(x):
        return tuple(sorted((tuple(x["boundary_a"]),tuple(x["boundary_b"]))))
    rows=[j for j in ev["junction_evidence"] if j["kind"]=="variant"]+ev["below_threshold_variant_links"]
    result={key(r):r["n_distinct_read_keys"] for r in rows}
    if len(result)!=len(rows):
        raise ValueError("Duplicate exact pair in baseline.")
    return result


def compare(bam, baseline, out, tolerances=(2,5,10,20)):
    ev0=baseline["bam_evidence"]
    settings=EvidenceSettings(**ev0["settings"])
    if settings.breakpoint_tolerance_bp:
        raise ValueError("Use an original exact-mode baseline report.")
    tolerances=(0,)+tuple(t for t in sorted(set(tolerances)) if t!=0)
    for t in tolerances:
        replace(settings,breakpoint_tolerance_bp=t).validate()
    graph=baseline["source_graph"]
    sample,assembly=graph["sample"],graph["assembly"]
    limits=SearchLimits(**baseline["limits"])
    regions=[Region(**r) for r in ev0["regions"]]
    records,regions,provenance=read_bam_evidence_records(bam,regions,confirmed=True,settings=settings)
    if provenance["source"]["bam_header_sha256"]!=ev0["source"]["bam_header_sha256"]:
        raise ValueError("BAM header differs from the saved exact report.")
    out=Path(out)
    out.mkdir(parents=True,exist_ok=False)
    summary=[]
    inventory=exact_inventory(ev0)
    for t in tolerances:
        if not _same_inputs(provenance["source"]["input_stamps"]):
            raise ValueError("BAM or BAI changed after the regional scan.")
        ev=build_graph_from_records(records,regions,sample=sample,assembly=assembly,
            settings=replace(settings,breakpoint_tolerance_bp=t),**provenance)
        report=reconstruct_regional_evidence(ev,limits)
        group=ev.get("breakpoint_clustering")
        if t==0:
            # Paths and file stamps can differ after mounting saved outputs.
            # Header and every other evidence field must match exactly.
            if {k:v for k,v in ev.items() if k!="source"} != {k:v for k,v in ev0.items() if k!="source"}:
                raise ValueError("Original exact regional evidence did not reproduce.")
            for k,v in report.items():
                if k!="bam_evidence" and baseline[k]!=v:
                    raise ValueError("Original graph result differs: "+k)
            print("Exact regional evidence and candidate replay: PASS",flush=True)
        else:
            rows=group["clusters"]
            members=[m for c in rows for m in c["members"]]
            original={tuple(sorted((tuple(m["boundary_a"]),tuple(m["boundary_b"])))):m["n_distinct_read_keys"] for m in members}
            if len(members)!=len(original) or original!=inventory:
                raise ValueError("Cluster provenance does not retain every original exact pair.")
            for c in rows:
                counts=[m["n_distinct_read_keys"] for m in c["members"]]
                if not max(counts)<=c["n_distinct_read_keys"]<=sum(counts):
                    raise ValueError("Invalid cluster support union.")
                if max(c["endpoint_spans_bp"])>t:
                    raise ValueError("Cluster exceeds endpoint span bound.")
                if (c["n_distinct_read_keys"]>=settings.min_variant_read_keys)!=c["accepted"]:
                    raise ValueError("Cluster threshold was not applied to union support.")
            print(f"{t} bp: exact member inventory and cluster bounds PASS",flush=True)
        chains=Counter(c["status"] for c in report["chain_comparison"]["assignments"])
        row=dict(tolerance_bp=t,
                 original_pairs=ev["diagnostics"]["distinct_observed_variant_links"],
                 grouped_pairs=ev["diagnostics"].get("distinct_clustered_variant_links",len(inventory)),
                 accepted_variants=ev["diagnostics"]["accepted_variant_links"],
                 segments=report["input_counts"]["segments"],
                 junctions=report["input_counts"]["junctions"],
                 tiny_segments=sum(s["end0"]-s["start0"]<=2 for s in ev["graph"]["segments"]),
                 candidates=report["n_candidates"],
                 unique_chains=chains["One_compatible_explored_candidate"],
                 ambiguous_chains=chains["Multiple_compatible_explored_candidates"],
                 unmatched_chains=chains["No_compatible_explored_candidate"],
                 search_status=report["search"]["status"])
        summary.append(row)
        report["comparison_provenance"]=dict(exact_graph_sha256=baseline["graph_sha256"],
            scope="Same regional BAM record snapshot and search bounds; original depth discovery was not repeated.")
        (out/f"report_{t}bp.json").write_text(json.dumps(report,indent=2,allow_nan=False))
        print(f"{t} bp | {row['accepted_variants']} variants | {row['segments']} segments | "
              f"{row['tiny_segments']} tiny segments | {row['candidates']} candidates | {row['search_status']}",flush=True)
    if not _same_inputs(provenance["source"]["input_stamps"]):
        raise ValueError("BAM or BAI changed during comparison.")
    with (out/"summary.tsv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(summary[0]),delimiter="\t")
        writer.writeheader();writer.writerows(summary)
    print("ALL BREAKPOINT SENSITIVITY REPLAY CHECKS PASSED")
    print("Scope: exact regional replay and coordinate sensitivity; no biological validation.")
    return summary


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bam",required=True,type=Path)
    parser.add_argument("--baseline",required=True,type=Path)
    parser.add_argument("--out",required=True,type=Path)
    parser.add_argument("--tolerances",nargs="+",type=int,default=[2,5,10,20])
    args=parser.parse_args()
    compare(args.bam,json.loads(args.baseline.read_text()),args.out,args.tolerances)
