"""Experimental shared-port connectivity audit of an unchanged exact BAM baseline.

Preview-only mode uses saved exact-pair counts, with union bounds rather than
claimed support. Live mode fetches the original regions once, replays the
strict graph, projects actual pairs and recomputes reference support. No truth
coordinates, realignment, production parameter changes or biological validation.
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
    Region,EvidenceSettings,read_bam_evidence_records,build_graph_from_records,
    reconstruct_regional_evidence,validate_regions,
)
from genomeloom.coherent_ports import exact_pair_counts,preview_from_counts
from genomeloom.reconstruction_engine import SearchLimits,reconstruct
from genomeloom.reference_run_search import ReferenceRunLimits,reconstruct_reference_runs
from validation.validate_evidence_recovery import check,load_report,report_equal,MAX_REPORT_BYTES


def load_baseline(path,member=None):
    if zipfile.is_zipfile(path):
        with zipfile.ZipFile(path) as z:
            names=z.namelist()
        candidates=[m for m in ("native_0bp.json","report_0bp.json","exact_reconstruction.json")
                    if m in names]
        if member is None:
            check(len(candidates)==1,"Choose --member for an archive with ambiguous or missing baseline.")
            member=candidates[0]
        return load_report(path,member)
    check(member is None,"--member applies only to a ZIP archive.")
    check(path.stat().st_size<=MAX_REPORT_BYTES,"Baseline JSON too large.")
    return json.loads(path.read_text())


def independent_reference_check(records,blocked,ev,settings):
    """Independently inventory verified spanning read keys at every graph cut.

    No projected boundary, variant read union or dosage is accepted as evidence
    for reference continuity. Handle duplicate/conflicting records separately.
    """
    seen={}
    conflicts=set()
    blocked=set(blocked)
    for r in records:
        a=r.alignment
        if a.mapq==255 or a.mapq<settings.min_mapq or a.aligned_bases<settings.min_aligned_bases:
            blocked.add(r.read_key)
            continue
        key=(r.read_key,a.geometry)
        if key in conflicts:
            continue
        if key in seen and seen[key]!=r:
            conflicts.add(key)
            blocked.add(r.read_key)
            del seen[key]
        else:
            seen[key]=r
    s=ev["graph"]["segments"]
    left={(r["chrom"],r["end0"]):r["id"] for r in s}
    right={(r["chrom"],r["start0"]):r["id"] for r in s}
    cuts=set(left)&set(right)
    actual={(j["boundary_a"][0],j["boundary_a"][1]):j["n_distinct_read_keys"]
            for j in ev["junction_evidence"] if j["kind"]=="reference"}
    # Iterate per chromosome, with binary lookup of possible anchored cuts.
    from bisect import bisect_left,bisect_right
    from collections import defaultdict
    by_chrom=defaultdict(list)
    for c,p in sorted(cuts):
        by_chrom[c].append(p)
    support=defaultdict(set)
    anchor=settings.reference_anchor
    for r in seen.values():
        if not r.structural_eligible or r.read_key in blocked:
            continue
        c=r.alignment.chrom
        pos=by_chrom[c]
        for lo,hi in r.matched_blocks:
            if hi-lo<2*anchor:
                continue
            for x in pos[bisect_left(pos,lo+anchor):bisect_right(pos,hi-anchor)]:
                support[c,x].add(r.read_key)
    expected={p:len(keys) for p,keys in support.items() if len(keys)>=settings.min_reference_read_keys}
    check(expected==actual,"Independent reference support replay differs.")
    check(ev["diagnostics"].get("reference_boundaries_below_support",0)==len(cuts)-len(expected),
          "Independent unsupported-reference boundary inventory differs.")


def validate(bundle,out,*,bam=None,member=None,tolerances=(2,5,10,20),run_bound=8,confirmed=False):
    bundle,out=Path(bundle),Path(out)
    check(not out.exists(),"Choose a new output directory.")
    tolerances=tuple(sorted(set(tolerances)))
    check(1<=len(tolerances)<=6,"Choose one to six nonzero tolerances.")
    prior=load_baseline(bundle,member)
    ev0=prior["bam_evidence"]
    settings=EvidenceSettings(**ev0["settings"])
    check(settings.breakpoint_tolerance_bp==0,"Exact baseline required.")
    regions=validate_regions([Region(**r) for r in ev0["regions"]])
    counts=exact_pair_counts(ev0)
    graph=prior["source_graph"]
    check(graph==ev0["graph"],"Saved evidence graph differs.")
    native_limits=SearchLimits(**prior["limits"])
    run_limits=ReferenceRunLimits(run_bound,native_limits.max_segment_occurrences,
                                  native_limits.max_candidates,native_limits.max_expansions)
    run_limits.validate()
    replay=reconstruct(graph,native_limits)
    check(all(replay[k]==prior[k] for k in ("graph_sha256","search","input_counts","n_candidates",
                                           "chain_comparison","candidates")),"Saved graph replay differs.")
    print("Saved exact graph and candidate replay: PASS",flush=True)
    previews={t:preview_from_counts(counts,regions,t) for t in tolerances}
    # Validate a complete one-to-one partition of observed pair identities.
    for preview in previews.values():
        rows=[m for r in preview["projected_pairs"] for m in r["members"]]
        inv={tuple(sorted((tuple(m["boundary_a"]),tuple(m["boundary_b"])))):m["n_distinct_read_keys"] for m in rows}
        check(len(rows)==len(inv) and inv==counts,"Projected original pair inventory differs.")
    summaries=[]
    reports={}
    if bam is not None:
        check(confirmed,"Supply --confirm-bam for live actual-record replay.")
        print("Fetching original declared BAM regions once…",flush=True)
        records,regions,provenance=read_bam_evidence_records(bam,regions,confirmed=True,settings=settings)
        source=provenance["source"]
        check(source["bam_header_sha256"]==ev0["source"]["bam_header_sha256"] and
              all(source["input_stamps"][k]["bytes"]==ev0["source"]["input_stamps"][k]["bytes"]
                  for k in ("bam","bai")),"Original BAM/BAI source identity differs.")
        kw=dict(sample=graph["sample"],assembly=graph["assembly"],settings=settings,**provenance)
        strict=build_graph_from_records(records,regions,**kw)
        report_equal(reconstruct_regional_evidence(strict,native_limits),prior)
        independent_reference_check(records,provenance["blocked_keys"],strict,settings)
        strict_runs=reconstruct_reference_runs(strict["graph"],run_limits,regions=strict["regions"])
        reports["strict_reference_runs.json"]=strict_runs
        print("Live exact evidence, candidate and independent reference replay: PASS",flush=True)
    for t,p in previews.items():
        rows=p["projected_pairs"]
        summary=dict(tolerance_bp=t,original_exact_pairs=len(counts),projected_pairs=len(rows),
                     guaranteed_threshold_pairs=sum(r["union_lower_bound"]>=settings.min_variant_read_keys for r in rows),
                     possibly_threshold_pairs=sum(r["union_upper_bound"]>=settings.min_variant_read_keys for r in rows),
                     protected_port_groups=sum(g["protected"] for g in p["port_groups"]),
                     live_reference_replay="Not_assessed")
        if bam is not None:
            check(_same_inputs(source["input_stamps"]),"BAM/BAI changed during replay.")
            ev=build_graph_from_records(records,regions,**kw,_experimental_port_tolerance=t)
            actual=ev["coherent_port_projection"]
            check(ev["settings"]==ev0["settings"] and ev["regions"]==ev0["regions"],"Unrelated settings changed.")
            check(actual["port_groups"]==p["port_groups"],"Saved-only and live port projection differ.")
            check(len(actual["projected_pairs"])==len(rows),"Projected pair inventory differs.")
            for a,b in zip(actual["projected_pairs"],rows):
                check(all(a[k]==v for k,v in b.items()),"Live projected original pair differs.")
                n=a["n_distinct_read_keys"]
                check(b["union_lower_bound"]<=n<=b["union_upper_bound"] and
                      a["accepted"]==(n>=settings.min_variant_read_keys),"Read union/threshold invariant failed.")
            check(sum(r["matched_alignment_bases"] for r in ev["segment_depth"])==
                  sum(r["matched_alignment_bases"] for r in strict["segment_depth"]),"Total matched bases changed.")
            independent_reference_check(records,provenance["blocked_keys"],ev,settings)
            n=reconstruct_regional_evidence(ev,native_limits)
            r=reconstruct_reference_runs(ev["graph"],run_limits,regions=ev["regions"])
            summary.update(live_reference_replay="PASS",
                           accepted_variants=sum(j["kind"]=="variant" for j in ev["junction_evidence"]),
                           reference_edges=sum(j["kind"]=="reference" for j in ev["junction_evidence"]),
                           n_segments=len(ev["graph"]["segments"]),native_circles=n["n_candidates"],
                           reference_run_circles=r["n_circular_candidates"],reference_run_open=r["n_open_candidates"],
                           circular_search=r["circular_search"]["status"],open_search=r["open_search"]["status"])
            reports[f"conditional_native_{t}bp.json"]=n
            reports[f"conditional_reference_runs_{t}bp.json"]=r
        summaries.append(summary)
        print(summary,flush=True)
    if bam is not None:
        check(_same_inputs(source["input_stamps"]),"BAM/BAI changed before output.")
    out.mkdir(parents=True,exist_ok=False)
    for t,p in previews.items():
        reports[f"preview_{t}bp.json"]=p
    digest=hashlib.sha256()
    with bundle.open("rb") as f:
        for chunk in iter(lambda:f.read(1024**2),b""):
            digest.update(chunk)
    reports["manifest.json"]=dict(schema_version=1,baseline_sha256=digest.hexdigest(),
        sample=graph["sample"],assembly=graph["assembly"],tolerances=list(tolerances),run_bound=run_bound,
        mode="Saved_count_bounds_only" if bam is None else "Live_conditional_graph_replay",
        strict_graph_replay="PASS",physical_localisation="Not_assessed",
        scope="Hypothesis projection, not exact observed junctions or biological validation.")
    for name,r in reports.items():
        (out/name).write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    with (out/"summary.tsv").open("x",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(summaries[0]),delimiter="\t")
        writer.writeheader()
        writer.writerows(summaries)
    print("ALL COHERENT PORT AUDIT CHECKS PASSED — "+("preview only; no graph changes." if bam is None else
          "conditional graphs only; original strict report unchanged."))
    print("Output:",out)
    return summaries


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bundle",type=Path,required=True,help="Exact baseline report ZIP/.bundle or JSON")
    p.add_argument("--member",help="Optional exact report member within ZIP")
    p.add_argument("--bam",type=Path,help="Omit for count-bound preview only")
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--tolerances",type=int,nargs="+",default=[2,5,10,20])
    p.add_argument("--run-bound",type=int,default=8)
    p.add_argument("--confirm-bam",action="store_true")
    a=p.parse_args()
    validate(a.bundle,a.out,bam=a.bam,member=a.member,tolerances=a.tolerances,
             run_bound=a.run_bound,confirmed=a.confirm_bam)
