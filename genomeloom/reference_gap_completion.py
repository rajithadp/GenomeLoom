"""Optional post-linked evidence-supported reference gap completion.

The development policy was chosen after revealing GL-V4-031 and is not
independently validated. This module never modifies depth seeding, the
original linked report, breakpoint evidence, or search limits. It creates
one separate coherent graph from a bounded proposed region plan and retains
the original exact full hypothesis inventory. It does not merge graph edges,
infer a physical ecDNA molecule, or select a unique architecture.
"""
from __future__ import annotations

from collections import defaultdict
from copy import deepcopy
from dataclasses import asdict
import hashlib
import json
import math
from pathlib import Path

from genomeloom.analysis_job import _same_inputs
from genomeloom.automatic_discovery import discover_bam
from genomeloom.bam_reconstruction import (
    Region, _matched_blocks, build_graph_from_records, read_bam_evidence_records,
    validate_regions,
)
from genomeloom.experimental_protocol import PORT_TOLERANCE_BP, replan_discovery
from genomeloom.linked_reconstruction import (
    LIMITS, SETTINGS, COMPLETE, INCOMPLETE, architecture_key, graph_pairs,
    independent_reference_check, reconstruct_linked_bam,
)
from genomeloom.linked_region_expansion import raw_record, raw_reasons
from genomeloom.reference_run_search import reconstruct_reference_runs

METHOD = "GenomeLoom experimental evidence-supported gap completion v1"
POLICY = dict(max_gap_bp=100_000, max_total_added_bp=200_000, tile_bp=5_000,
              min_tile_fold=1.5, min_gap_fold=3.0, min_cut_keys=2,
              anchor_bp=20, max_fetched_records=100_000)
SCOPE = ("Post-hoc V4 development policy: bounded local gap screen and one separately "
         "reconstructed coherent graph. Original linked hypotheses are preserved; exact "
         "inventory unions do not imply coexisting molecules or a joined graph. Sampled "
         "crossing support is not all-position continuity or biological validation.")
KEYS = ("junction", "circle", "open")
SEARCH_COMPLETE = "Complete_within_declared_bounds"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def gaps_for(rows):
    if not rows:
        return []
    rs = validate_regions([Region(**r) for r in rows])
    return [(a.chrom, a.end0, b.start0) for a,b in zip(rs, rs[1:])
            if a.chrom == b.chrom and 0 < b.start0-a.end0 <= POLICY["max_gap_bp"]]


def merge_intervals(rows):
    out = []
    for a,b in sorted(rows):
        if out and a <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], b))
        else:
            out.append((a,b))
    return out


def gap_stats(gap, observations, median):
    """Actual blocks only. Count primary aligned bases per distinct local key;
    count any structurally eligible single uninterrupted record at each cut.
    Do not infer cross-gap coherence merely from the aggregate."""
    chrom,a,b = gap
    require(0 < b-a <= POLICY["max_gap_bp"], "Invalid bounded gap")
    require(math.isfinite(median) and median >= 0, "Invalid depth median")
    groups = defaultdict(set)
    for key,primary,blocks in observations:
        groups[key].add((primary, tuple(blocks)))
    primary = {}
    all_blocks = []
    conflicts = 0
    for key,rs in groups.items():
        prim = [blocks for p,blocks in rs if p]
        if len(prim) > 1:
            conflicts += 1
            continue
        if prim:
            primary[key] = merge_intervals(prim[0])
        all_blocks.extend((key,blocks) for _,blocks in rs)
    tiles = []
    for x in range(a,b,POLICY["tile_bp"]):
        y = min(x+POLICY["tile_bp"],b)
        count = sum(max(0,min(y,e)-max(x,s))
                    for blocks in primary.values() for s,e in blocks)
        tiles.append(dict(start0=x,end0=y,matched_bases=count,depth=count/(y-x)))
    mean = sum(t["matched_bases"] for t in tiles)/(b-a)
    anchor = POLICY["anchor_bp"]
    cuts = [
        dict(position0=x,distinct_read_keys=len({
            key for key,blocks in all_blocks
            if any(s <= x-anchor and e >= x+anchor for s,e in blocks)
        })) for x in sorted(set(range(a,b,POLICY["tile_bp"])) | {b})
    ]
    reasons = []
    if median <= 0:
        reasons.append("Nonpositive_genome_depth")
    if any(t["depth"] < median*POLICY["min_tile_fold"] for t in tiles):
        reasons.append("Tile_depth_below_fold")
    if mean < median*POLICY["min_gap_fold"]:
        reasons.append("Mean_depth_below_fold")
    if any(c["distinct_read_keys"] < POLICY["min_cut_keys"] for c in cuts):
        reasons.append("Insufficient_reference_crossing_keys")
    return dict(chrom=chrom,start0=a,end0=b,length_bp=b-a,median_primary_depth=median,
                mean_primary_depth=mean,mean_fold=mean/median if median else None,
                conflicting_local_primary_keys=conflicts,tiles=tiles,cuts=cuts,
                admitted=not reasons,reasons=reasons)


def audit_gaps(bam, regions, discovery, *, confirmed=False):
    """Read directly from the declared indexed BAM; no truth or external targets."""
    require(confirmed is True, "Explicitly opt into experimental gap completion")
    import pysam
    source = discovery["source"]
    stamps = source["input_stamps"]
    require(set(stamps)=={"bam","bai"} and _same_inputs(stamps), "BAM snapshot changed")
    path = Path(bam).expanduser().resolve(strict=True)
    index = Path(stamps["bai"]["path"]).resolve()
    require(path==Path(stamps["bam"]["path"]).resolve() and path.suffix.lower()==".bam"
            and index in (Path(str(path)+".bai"),path.with_suffix(".bai")),
            "Provide the original indexed BAM")

    result = []
    total_records = 0
    with pysam.AlignmentFile(str(path),"rb",require_index=True,index_filename=str(index)) as f:
        require(f.is_bam and f.check_index()
                and f.header.to_dict().get("HD",{}).get("SO")=="coordinate"
                and hashlib.sha256(str(f.header).encode()).hexdigest()==source["bam_header_sha256"],
                "BAM header/index differs")
        lengths = dict(zip(f.references,f.lengths))
        require(all(r["chrom"] in lengths and r["end0"]<=lengths[r["chrom"]] for r in regions),
                "Region outside reference dictionary")
        for gap in gaps_for(regions):
            c,a,b = gap
            anchor = POLICY["anchor_bp"]
            obs = []
            for rec in f.fetch(c,max(0,a-anchor),min(lengths[c],b+anchor)):
                total_records += 1
                require(total_records <= POLICY["max_fetched_records"], "Gap audit fetch bound exceeded")
                raw = raw_record(rec,lengths)
                if raw is not None and not raw_reasons(raw,SETTINGS):
                    blocks,_ = _matched_blocks(raw.alignment)
                    obs.append((raw.key,raw.primary,blocks))
            result.append(gap_stats(gap,obs,discovery["median_primary_depth"]))
    require(_same_inputs(discovery["source"]["input_stamps"]), "BAM changed during gap audit")
    return result


def proposed_regions(rows, audits):
    rs = validate_regions([Region(**r) for r in rows])
    possible = set(gaps_for(rows))
    admitted = {(g["chrom"],g["start0"],g["end0"]) for g in audits if g["admitted"]}
    require(admitted <= possible, "Gap outside declared plan")
    if sum(b-a for _,a,b in admitted) > POLICY["max_total_added_bp"]:
        return rows,"Withheld_total_gap_budget"
    out = []
    for r in rs:
        if out and (r.chrom,out[-1].end0,r.start0) in admitted:
            prev = out.pop()
            out.append(Region(r.chrom,prev.start0,r.end0))
        else:
            out.append(r)
    if not admitted:
        return rows,"No_admitted_gaps"
    try:
        validate_regions(out)
    except ValueError:
        return rows,"Withheld_region_budget"
    return [asdict(r) for r in out],"Admitted"


def coherent(bam, sample, regions, source):
    rows = [Region(**r) for r in regions]
    records,rs,p = read_bam_evidence_records(bam,rows,confirmed=True,settings=SETTINGS)
    require(all(p["source"][k]==source[k] for k in ("input_stamps","bam_header_sha256")),
            "Regional source differs from discovery")
    ev = build_graph_from_records(records,rs,sample=sample,assembly="Synthetic",
               settings=SETTINGS,_experimental_port_tolerance=PORT_TOLERANCE_BP,**p)
    independent_reference_check(records,p["blocked_keys"],ev,SETTINGS)
    report = reconstruct_reference_runs(ev["graph"],LIMITS,regions=ev["regions"])
    return dict(graph_sha256=report["graph_sha256"],
                n_circular_candidates=report["n_circular_candidates"],
                n_open_candidates=report["n_open_candidates"],
                circle=sorted({architecture_key(c,True) for c in report["circular_candidates"]}),
                open=sorted({architecture_key(c,False) for c in report["open_candidates"]}),
                junction=sorted(graph_pairs(report["source_graph"])),
                circular_search=report["circular_search"]["status"],
                open_search=report["open_search"]["status"])


def digest(data):
    return hashlib.sha256(json.dumps(data,sort_keys=True,allow_nan=False).encode()).hexdigest()


def union_hypotheses(a,b):
    # JSON-normalize tuples and lists; distinguish exact hypotheses, not fuzzy
    # proximity. Never merge graph edges or construct a new traversal here.
    return {k:[v for _,v in sorted({digest(x): x for x in a[k]+b[k]}.items())]
            for k in KEYS}


def _verify_live_inputs(baseline, discovery):
    require(baseline["source"]==discovery["source"],"Original linked source differs")
    require(_same_inputs(discovery["source"]["input_stamps"]) and
            _same_inputs(baseline["reference"]["input_stamps"]),
            "BAM/index or verified reference changed")


def _augment_live(bam, baseline, discovery):
    """Internal consumer of an original linked report just built on this BAM."""
    _verify_live_inputs(baseline,discovery)
    rows=baseline["regions"]
    r=dict(candidate_gaps=gaps_for(rows),audits=[],original_regions=deepcopy(rows),
           proposed_regions=deepcopy(rows),expanded=None)
    augmented=deepcopy(baseline["methods"]["full"])
    if not r["candidate_gaps"]:
        return dict(r,status="No_candidate_gaps"),augmented
    try:
        r["audits"]=audit_gaps(bam,rows,discovery,confirmed=True)
        plan,status=proposed_regions(rows,r["audits"])
        r.update(proposed_regions=plan,status=status)
        if status=="Admitted":
            original=coherent(bam,baseline["sample"],rows,discovery["source"])
            expected=next((x for x in baseline["scenarios"]
                           if x["id"]=="coherent_20" and x["status"]=="Searched"),None)
            require(expected is not None,"No original coherent graph to replay")
            require(original["graph_sha256"]==expected["graph_sha256"]
                    and original["n_circular_candidates"]==expected["circles"]
                    and original["n_open_candidates"]==expected["open"]
                    and original["circular_search"]==expected["circular_search"]
                    and original["open_search"]==expected["open_search"],
                    "Original coherent graph replay differs")
            r["original_coherent"]=original
            expanded=coherent(bam,baseline["sample"],plan,discovery["source"])
            r["expanded"]=expanded
            r["status"]=("Added_completed_coherent" if
                         expanded["circular_search"]==expanded["open_search"]==SEARCH_COMPLETE
                         else "Added_incomplete_coherent")
            augmented.update(union_hypotheses(augmented,expanded))
            if r["status"]=="Added_incomplete_coherent":
                augmented["status"]=INCOMPLETE
                augmented["issues"].append("Incomplete_gap_completed_coherent_search")
        elif status.startswith("Withheld_"):
            augmented["status"]=INCOMPLETE
            augmented["issues"].append(status)
    except ValueError as exc:
        # Keep the original result, but never declare a failed optional search
        # complete. Live source changes are errors, not biological no-calls.
        r.update(status="Preview_failed",message=str(exc),expanded=None)
        augmented=deepcopy(baseline["methods"]["full"])
        augmented["status"]=INCOMPLETE
        augmented["issues"].append("Gap_completion_failed:"+str(exc))
    _verify_live_inputs(baseline,discovery)
    return r,augmented


def reconstruct_gap_augmented_bam(bam, *, sample, assembly, reference,
                                  reference_sha256, confirmed=False,
                                  progress=None, emit=None):
    """Opt-in sibling API; existing reconstruction and UI defaults unchanged.

    The original local linked protocol runs unchanged on verified live inputs.
    The gap screen sees only its declared regions and actual alignment records.
    A successful proposal triggers one independent coherent graph search, not
    conditional-overlap re-enumeration, on the larger plan. The original full,
    review and ambiguity-aware inventories remain available in original_linked;
    augmented_full is an unranked exact hypothesis union, not a graph or ranking.
    """
    require(confirmed is True,"Explicitly opt into experimental gap completion")
    depth=discover_bam(bam,sample=sample,assembly=assembly,confirmed=True,progress=progress)
    discovery=replan_discovery(depth,confirmed=True)
    baseline=reconstruct_linked_bam(bam,sample=sample,assembly=assembly,reference=reference,
                 reference_sha256=reference_sha256,variant="local",confirmed=True,
                 discovery=discovery,progress=progress,emit=emit)
    gap,augmented=_augment_live(bam,baseline,discovery)
    _verify_live_inputs(baseline,discovery)
    return dict(schema_version=1,method=METHOD,scope=SCOPE,policy=deepcopy(POLICY),
                sample=sample,assembly=assembly,source=deepcopy(discovery["source"]),
                reference=deepcopy(baseline["reference"]),
                original_linked=baseline,gap_completion=gap,augmented_full=augmented,
                physical_localisation="Not_assessed")
