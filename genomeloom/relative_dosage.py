"""Matched-filter primary alignment depth and conditional relative dosage.

No absolute copy number, purity, ploidy, bias correction, uncertainty model,
junction copy-number conversion, fitted abundance or topology classification.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import tempfile

from genomeloom.analysis_job import _same_inputs
from genomeloom.automatic_discovery import (
    discovery_from_depths, MIN_MAPQ, EXCLUDED_FLAGS, MAX_WINDOWS,
)
from genomeloom.reconstruction_engine import validate_graph
from genomeloom.topology_competition import compare_topologies

METHOD="GenomeLoom matched-filter relative dosage v0.1"
PRIMITIVE=f"samtools bedcov -Q {MIN_MAPQ} -G {hex(EXCLUDED_FLAGS)} -j -X"
SCOPE=(
    "Relative depth in units of the median complete 100 kb autosomal primary-depth window. "
    "Exactly the discovery coverage primitive is used for individual graph segments. "
    "A candidate's conditional single-architecture ceiling is min(relative depth / "
    "segment occurrences) over assessed segments, if depth signal is proportional "
    "to dosage with a shared scale and all measured signal is available to that "
    "architecture. This is a descriptive model calculation, not a statistical "
    "upper bound on biological copy number or abundance. Short segments and "
    "segments outside the autosomal baseline are not used in ceilings. Missing "
    "segments make the ceiling partial; zero baseline prevents normalization. "
    "No automatic candidate exclusion, depth-to-junction CN conversion, absolute "
    "CN calibration, GC/mappability, purity/ploidy correction or physical ecDNA call."
)


def _require(ok,message):
    if not ok:
        raise ValueError(message)


def _digest(obj):
    return hashlib.sha256(json.dumps(obj,sort_keys=True,separators=(",",":"),allow_nan=False).encode()).hexdigest()


def _validated_inputs(report,discovery):
    ev=report["bam_evidence"]
    graph=report["source_graph"]
    _require(graph==ev["graph"],"BAM evidence graph differs from the selected graph.")
    validate_graph(graph)
    raw={k:v for k,v in discovery.items() if k!="snapshot_sha256"}
    if "snapshot_sha256" in discovery:
        _require(_digest(raw)==discovery["snapshot_sha256"],"Discovery snapshot hash differs.")
    source=raw["source"]
    _require(source["sample"]==graph["sample"] and source["assembly"]==graph["assembly"],
             "Discovery sample or assembly differs.")
    _require(source["input_stamps"]==ev["source"]["input_stamps"] and
             source["bam_header_sha256"]==ev["source"]["bam_header_sha256"],
             "Discovery and structural evidence are not from the same file snapshot.")
    _require(source["coverage_primitive"]==PRIMITIVE,"Discovery depth filter is incompatible.")
    rows=raw["depth_windows"]
    _require(isinstance(rows,list) and len(rows)<=MAX_WINDOWS,"Discovery window budget exceeded.")
    text="".join("\t".join(map(str,row))+"\n" for row in rows)
    # Exact replay checks full window inventory, settings, baseline and seed plan.
    replay=discovery_from_depths(text,raw["autosome_lengths"])
    for k,v in replay.items():
        _require(raw.get(k)==v,"Discovery depth replay differs: "+k)
    return graph,source,raw


def _parse_segments(text,segments):
    allowed={(s["chrom"],s["start0"],s["end0"]):s["id"] for s in segments}
    counts={}
    for line in text.splitlines():
        if not line:
            continue
        fields=line.split("\t")
        _require(len(fields)==4,"Expected four-column segment bedcov output.")
        key=(fields[0],int(fields[1]),int(fields[2]))
        n=int(fields[3])
        _require(key in allowed and allowed[key] not in counts and 0<=n<=10**15,
                 "Unknown, duplicate or invalid segment depth row.")
        counts[allowed[key]]=n
    _require(len(counts)==len(segments),"Incomplete primary segment depth inventory.")
    return counts


def measure_primary_segment_counts(report,discovery):
    """Use exactly the same BAM snapshot and matched-base bedcov as discovery."""
    graph,source,_=_validated_inputs(report,discovery)
    stamps=source["input_stamps"]
    _require(_same_inputs(stamps),"BAM or BAI changed since discovery.")
    import pysam
    _require(source["pysam_version"]==pysam.__version__ and
             source["samtools_version"]==pysam.__samtools_version__,
             "Coverage tool versions differ from discovery. Generate a fresh discovery snapshot.")
    bam,idx=stamps["bam"]["path"],stamps["bai"]["path"]
    with pysam.AlignmentFile(bam,"rb",require_index=True,index_filename=idx) as f:
        _require(f.is_bam and f.check_index() and f.header.to_dict().get("HD",{}).get("SO")=="coordinate",
                 "Use an indexed coordinate-sorted BAM.")
        _require(hashlib.sha256(str(f.header).encode()).hexdigest()==source["bam_header_sha256"],
                 "BAM header differs from discovery.")
        refs=dict(zip(f.references,f.lengths))
        for s in graph["segments"]:
            _require(s["chrom"] in refs and 0<=s["start0"]<s["end0"]<=refs[s["chrom"]],
                     "Segment lies outside the declared BAM reference.")
    with tempfile.TemporaryDirectory(prefix="genomeloom-relative-dose-") as directory:
        bed=Path(directory)/"segments.bed"
        bed.write_text("".join(f"{s['chrom']}\t{s['start0']}\t{s['end0']}\n" for s in graph["segments"]))
        try:
            text=pysam.bedcov("-Q",str(MIN_MAPQ),"-G",hex(EXCLUDED_FLAGS),"-j","-X",str(bed),bam,idx)
        except pysam.SamtoolsError as exc:
            raise ValueError("Primary segment depth scan failed: "+str(exc)) from exc
    _require(_same_inputs(stamps),"BAM or BAI changed during primary segment depth scan.")
    return dict(graph_sha256=report["graph_sha256"],discovery_sha256=_digest({k:v for k,v in discovery.items() if k!="snapshot_sha256"}),
                source=source,coverage_primitive=PRIMITIVE,
                matched_alignment_bases=_parse_segments(text,graph["segments"]))


def _ceiling(candidate,by_segment,topology):
    used=[]
    missing=[]
    for sid,n in sorted(candidate["segment_multiplicities"].items()):
        row=by_segment[sid]
        if row["capacity_status"]!="Assessed":
            missing.append(dict(segment_id=sid,occurrences=n,reason=row["capacity_status"]))
        else:
            used.append(dict(segment_id=sid,occurrences=n,
                             relative_depth=row["relative_depth"],
                             relative_depth_per_occurrence=row["relative_depth"]/n))
    ceiling=min((r["relative_depth_per_occurrence"] for r in used),default=None)
    return dict(candidate_id=candidate["id"],topology=topology,
                traversal_length_bp=candidate["traversal_length_bp"],
                capacity_status="Not_assessed" if not used else "Partial" if missing else "All_segments_assessed",
                conditional_relative_ceiling=ceiling,assessed_segments=used,unassessed_segments=missing,
                limiting_segments=[r["segment_id"] for r in used if r["relative_depth_per_occurrence"]==ceiling])


def relative_dosage_from_counts(report,discovery,measurement,*,min_segment_bp=1000):
    """Pure replay on validated primary segment counts; no new graph/candidate inference."""
    _require(type(min_segment_bp) is int and 1<=min_segment_bp<=100000,
             "Minimum assessed segment length must be 1–100,000 bp.")
    graph,source,raw=_validated_inputs(report,discovery)
    _require(measurement["graph_sha256"]==report["graph_sha256"] and
             measurement["discovery_sha256"]==_digest(raw) and measurement["source"]==source and
             measurement["coverage_primitive"]==PRIMITIVE,
             "Measured depth provenance does not match the discovery and graph.")
    counts=measurement["matched_alignment_bases"]
    _require(set(counts)=={s["id"] for s in graph["segments"]} and
             all(type(n) is int and 0<=n<=10**15 for n in counts.values()),
             "Primary counts must cover every graph segment exactly once.")
    topology=compare_topologies(report)
    baseline=raw["median_primary_depth"]
    rows=[]
    for s in graph["segments"]:
        length=s["end0"]-s["start0"]
        depth=counts[s["id"]]/length
        in_baseline=s["chrom"] in raw["autosome_lengths"]
        ratio=depth/baseline if baseline>0 and in_baseline else None
        status=("Outside_autosomal_baseline" if not in_baseline else
                "Zero_baseline" if baseline==0 else
                "Below_minimum_segment_length" if length<min_segment_bp else "Assessed")
        rows.append(dict(segment_id=s["id"],chrom=s["chrom"],start0=s["start0"],end0=s["end0"],length_bp=length,
                         matched_primary_alignment_bases=counts[s["id"]],mean_primary_depth=depth,
                         relative_depth=ratio,capacity_status=status))
    by_segment={r["segment_id"]:r for r in rows}
    ceilings=[_ceiling(c,by_segment,"Circular") for c in report["candidates"]]+[
        _ceiling(c,by_segment,"Open") for c in topology["open_candidates"]]
    return dict(schema_version=1,method=METHOD,scope=SCOPE,
                graph_sha256=report["graph_sha256"],sample=graph["sample"],assembly=graph["assembly"],
                discovery_sha256=measurement["discovery_sha256"],source=source,
                settings=dict(min_segment_bp=min_segment_bp,coverage_primitive=PRIMITIVE),
                baseline_primary_depth=baseline,normalization_status="Available" if baseline>0 else "Zero_baseline",
                segment_depth=rows,candidate_dosage=ceilings,
                circular_search=topology["circular_search"],open_search=topology["open_search"],
                physical_localisation="Not_assessed",absolute_copy_number="Not_assessed")


def measure_relative_dosage(report,discovery,*,min_segment_bp=1000):
    measurement=measure_primary_segment_counts(report,discovery)
    return relative_dosage_from_counts(report,discovery,measurement,min_segment_bp=min_segment_bp)
