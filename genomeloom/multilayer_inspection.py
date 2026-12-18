"""Presentation-only occurrence drilldown and audited sequence CN projection.

The integrated report remains the authority. Sequence values are caller graph
capacities already used by the all-path audit, never estimated cellular dosage.
"""
from __future__ import annotations

from collections import Counter
import math

from genomeloom.graph_consistency import vkey

CN_LAYER = "Graph sequence copy number"


def checked_fragments(report, fragments):
    checks=report["structure"]["fragment_checks"]
    if len(checks)!=len(fragments):
        raise ValueError("Fragment checks do not match the reported occurrence count.")
    rows=[]
    for f,c in zip(fragments,checks):
        if (c["path_id"],c["fragment_order"],c["segment_id"],c["chrom"],c["start"],c["end"],c["orientation"]) != (
                f["path_id"],f["order"],f["segment_id"],f["chrom"],f["source_start"],f["source_end"],f["orientation"]):
            raise ValueError("Fragment check does not match the reported occurrence.")
        rows.append(dict(c))
    return rows


def _lines(value):
    lines=[int(x) for x in value.split(";")] if value else []
    if any(x<=0 for x in lines) or len(lines)!=len(set(lines)):
        raise ValueError("Invalid source graph line inventory in copy-number snapshot.")
    return lines


def _sequence_groups(rows):
    by_line={}
    for group in rows:
        if group["group_type"]!="sequence":
            continue
        lines=_lines(group["graph_lines"])
        if len(lines)!=1 or group["n_candidate_edges"]!=1 or lines[0] in by_line:
            raise ValueError("Sequence capacity group must identify exactly one original graph line.")
        by_line[lines[0]]=group
    return by_line


def project_audited_sequence_cn(report, path, fragments, checks):
    """Replay stored graph line tilings in the reported traversal orientation.

    Suppress the whole CN layer if the original all-path flow audit did not
    complete. Never fill gaps, choose ambiguous graph lines, re-run the audit
    or distribute one group's capacity over repeated occurrences.
    """
    flow=report["flow"]
    if flow["status"]!="Audited":
        return [],dict(layer=CN_LAYER,status="Not_assessed",source="All-path flow audit",
                       n_sequence_occurrences=None,error=flow.get("error"))
    if not flow.get("summary") or not path["graph_consistent"]:
        raise ValueError("Audited flow snapshot lacks a consistent selected path.")
    full=_sequence_groups(flow["groups"])
    used=_sequence_groups(flow["selected_groups"])
    expected=Counter()
    for c in checks:
        lines=_lines(c["graph_sequence_lines"])
        if (c["mapping_status"] not in ("Exact","Tiled") or not lines
                or len(lines)!=c["n_sequence_edges"]):
            raise ValueError("Audited fragment has an unavailable or inconsistent tiling.")
        expected.update(lines)
    if set(expected)!=set(used) or not set(used).issubset(full):
        raise ValueError("Selected sequence capacity group inventory differs from the fragment checks.")
    for line,g in used.items():
        if (any(g.get(k)!=v for k,v in full[line].items())
                or g["selected_path_id"]!=path["path_id"]
                or g["selected_path_traversals"]!=expected[line]
                or g["selected_path_demand"]!=expected[line]*path["path_copy_count"]):
            raise ValueError("Selected sequence group's reported allocation does not match the report.")
        for k in ("graph_CN","reported_path_demand","selected_path_demand"):
            if not math.isfinite(g[k]):
                raise ValueError("Non-finite reported copy-number value.")

    out=[]
    for f,c in zip(fragments,checks):
        offset=f["path_start0"]
        forward=f["orientation"]=="+"
        next_base=f["source_start"] if forward else f["source_end"]
        for tile,line in enumerate(_lines(c["graph_sequence_lines"]),1):
            g=used[line]
            a,b=vkey(g["vertex_a"]),vkey(g["vertex_b"])
            lo,hi=a[1],b[1]
            length=hi-lo+1
            if (a[0]!=f["chrom"] or b[0]!=f["chrom"] or a[2]!="-" or b[2]!="+"
                    or not f["source_start"]<=lo<=hi<=f["source_end"]
                    or length!=g["sequence_inclusive_bp"]
                    or (lo if forward else hi)!=next_base):
                raise ValueError("Sequence copy-number tile does not match the stored oriented fragment.")
            out.append(dict(path_id=path["path_id"],fragment_order=f["order"],
                segment_id=f["segment_id"],tile_order=tile,graph_line=line,chrom=f["chrom"],
                source_start=lo,source_end=hi,orientation=f["orientation"],length_bp=length,
                path_start0=offset,path_end0=offset+length,graph_CN=g["graph_CN"],
                all_path_demand=g["reported_path_demand"],selected_path_group_demand=g["selected_path_demand"],
                selected_path_group_traversals=g["selected_path_traversals"],
                allocation_review_status=g["review_status"],
                has_negative_reported_CN=g["has_negative_reported_CN"]))
            offset+=length
            next_base=hi+1 if forward else lo-1
        if offset!=f["path_end0"]:
            raise ValueError("Sequence copy-number tiles do not cover the complete stored fragment.")
    return out,dict(layer=CN_LAYER,source="All-path flow audit",status="Audited",
                    n_sequence_occurrences=len(out),n_distinct_graph_lines=len(used),
                    n_negative_occurrences=sum(r["has_negative_reported_CN"] for r in out),error=None)


def fragment_inspection(data, order):
    """Return all evidence rows incident on one occurrence, not just its ID."""
    hits=[f for f in data["fragments"] if f["order"]==order]
    if len(hits)!=1:
        raise ValueError("Select an existing fragment occurrence.")
    checks=[c for c in data["fragment_checks"] if c["fragment_order"]==order]
    if len(checks)!=1:
        raise ValueError("Missing or duplicate fragment check.")
    junctions=[]
    for j in data["junctions"]:
        kind,own=j["check_type"],j["order"]
        if (own==order or (kind=="Between_fragments" and own+1==order)
                or (kind=="Circular_closure" and order==1)):
            junctions.append(dict(j))
    # Do not sum candidates across occurrences: one scan may cover several.
    return dict(fragment=dict(hits[0]),fragment_check=dict(checks[0]),
                sequence_copy_number=[dict(r) for r in data["sequence_copy_number"] if r["fragment_order"]==order],
                annotation_pieces=[dict(r) for r in data["annotation_pieces"] if r["fragment_order"]==order],
                classifier_pieces=[dict(r) for r in data["classifier_pieces"] if r["fragment_order"]==order],
                junctions=junctions)
