"""Loss-preserving coordinates for visualising one integrated report snapshot.

This is a presentation adapter. It neither rescans BAM nor reruns a projection
or classification. Optional missing evidence is kept distinct from zero results.
"""
from __future__ import annotations

from collections import Counter
import hashlib
import json

from genomeloom.graph_consistency import vkey
from genomeloom.multilayer_inspection import CN_LAYER, checked_fragments, project_audited_sequence_cn

SCOPE = (
    "Reported path coordinates, caller graph copy-number values, projected interval pieces, graph existence checks and "
    "optional pairwise BAM candidate evidence. No physical ecDNA assignment, "
    "full-path phasing, read realignment, or functional inference."
)
LAYERS = (CN_LAYER, "Genes", "Regulatory intervals", "Classifier feature intervals",
          "Graph junction checks", "BAM candidate scans")


def _fragment_map(path):
    rows = []
    offset = 0
    for order, source in enumerate(path["ordered_fragments"], 1):
        length = source["source_end"] - source["source_start"] + 1
        if (source["order"] != order or source["path_id"] != path["path_id"]
                or length <= 0 or source["length_bp"] != length
                or source["orientation"] not in ("+", "-")):
            raise ValueError("Invalid ordered fragment in report.")
        rows.append(dict(source, path_start0=offset, path_end0=offset + length))
        offset += length
    if not rows or offset != path["length_bp"] or len(rows) != path["n_fragments"]:
        raise ValueError("Reported path length or fragment count differs from ordered fragments.")
    return rows


def _validate_piece(piece, fragments, path_id, origin):
    """Check that the already-projected piece belongs to this fragment occurrence."""
    order = piece["fragment_order"]
    if origin not in ("0-based inclusive", "1-based inclusive") or not 1 <= order <= len(fragments):
        raise ValueError("Projected piece has no declared origin or matching fragment.")
    f = fragments[order - 1]
    shift = int(origin == "1-based inclusive")
    lo, hi = f["source_start"] - shift, f["source_end"] + 1 - shift
    a, b = piece["overlap_start0"], piece["overlap_end0"]
    offset = f["path_start0"]
    expected = ((offset+a-lo,offset+b-lo) if f["orientation"] == "+"
                else (offset+hi-b,offset+hi-a))
    if (piece["path_id"] != path_id or piece["segment_id"] != f["segment_id"]
            or piece["fragment_orientation"] != f["orientation"] or piece["chrom"] != f["chrom"]
            or not lo <= a < b <= hi or piece["overlap_bp"] != b-a
            or (piece["path_start0"],piece["path_end0"]) != expected):
        raise ValueError("Projected piece does not match stored oriented fragment coordinates.")
    return dict(piece)


def junction_positions(check, fragments, topology):
    """Locate a graph-check occurrence on the 0-based path boundary axis.

    Within-fragment checks are reported in forward reference order regardless
    of path orientation. Circular closure has TWO displayed end markers, but
    remains ONE occurrence. No assumption about the AA coordinate origin is
    needed for differences between source coordinates of the same fragment.
    """
    order, kind = check["order"], check["check_type"]
    n = len(fragments)
    length = fragments[-1]["path_end0"]
    if not 1 <= order <= n:
        raise ValueError("Junction check has an invalid fragment order.")
    f = fragments[order - 1]
    if kind == "Between_fragments" and order < n:
        return [f["path_end0"]]
    if kind == "Circular_closure" and order == n and topology == "Reported cyclic path":
        return [0,length]
    if kind == "Linear_start_source" and order == 1 and topology == "Reported linear path":
        return [0]
    if kind == "Linear_end_source" and order == n and topology == "Reported linear path":
        return [length]
    if kind == "Within_tiled_fragment":
        a,b = vkey(check["vertex_a"]),vkey(check["vertex_b"])
        if (a[0] != f["chrom"] or b[0] != f["chrom"] or a[2] != "+" or b[2] != "-"
                or b[1] != a[1]+1 or not f["source_start"] <= a[1] < f["source_end"]):
            raise ValueError("Tiled junction does not identify a reference-internal boundary.")
        delta = (a[1]-f["source_start"]+1 if f["orientation"] == "+"
                 else f["source_end"]-a[1])
        return [f["path_start0"] + delta]
    raise ValueError("Unexpected junction check type or order for reported path.")


def _junction_rows(report, path, fragments):
    checks = report["structure"]["junction_checks"]
    reads = report["reads"]
    assessment = reads["profile"] or reads["plan"]
    occurrences = {}
    if assessment is not None:
        for record in assessment["occurrences"]:
            occurrence_id = record["occurrence_id"]
            if occurrence_id in occurrences:
                raise ValueError("Duplicate read evidence occurrence ID.")
            occurrences[occurrence_id] = record
        if set(occurrences) != set(range(1,len(checks)+1)):
            raise ValueError("Read evidence occurrences do not match graph check count.")
    rows = []
    fields = ("plan_status", "scan_id", "scan_status", "coverage_status", "evidence_status",
              "n_candidate_read_keys", "n_partner_geometry_observed", "n_SA_only", "error")
    for ident, check in enumerate(checks,1):
        if check["path_id"] != path["path_id"]:
            raise ValueError("Graph check belongs to another path.")
        record = occurrences.get(ident)
        if record is not None and any(record.get(k) != v for k,v in check.items()):
            raise ValueError("Read evidence occurrence does not match the structural check.")
        extra = {k:record.get(k) if record is not None else None for k in fields}
        if extra["scan_status"] == "Completed":
            # Never infer a read result from a graph match, even if the scan plan exists.
            label = extra["evidence_status"] or "Not_assessed"
        elif extra["scan_status"]:
            label = extra["scan_status"]
        elif extra["plan_status"] and extra["plan_status"] != "Eligible":
            label = extra["plan_status"]
        elif assessment is None and report["provenance"]["coordinate_origin"] is None:
            label = "Origin_not_declared"
        else:
            label = reads["status"]
        rows.append(dict(check, occurrence_id=ident,
                         path_positions0=junction_positions(check,fragments,path["topology"]),
                         read_display_status=label, **extra))
    if len(rows) != path["n_junction_checks"]:
        raise ValueError("Graph check count differs from report summary.")
    return rows


def build_multilayer_data(report):
    """Adapt authoritative JSON into figure-ready records without mutating it."""
    path = report["selected_path"]
    origin = report["provenance"]["coordinate_origin"]
    digest = hashlib.sha256(json.dumps(report,sort_keys=True,ensure_ascii=False,
                                      allow_nan=False).encode("utf-8")).hexdigest()
    data = dict(scope=SCOPE, source_report_sha256=digest, provenance=dict(report["provenance"]),
                path_id=path["path_id"] if path else None, topology=path["topology"] if path else None,
                path_length_bp=path["length_bp"] if path else None,
                path_copy_count=path["path_copy_count"] if path else None,
                fragments=[],fragment_checks=[],sequence_copy_number=[],
                annotation_pieces=[], classifier_pieces=[], junctions=[], track_status=[])
    if not path:
        return data
    fragments = data["fragments"] = _fragment_map(path)
    checks = data["fragment_checks"] = checked_fragments(report,fragments)
    data["sequence_copy_number"],cn_status=project_audited_sequence_cn(report,path,fragments,checks)
    data["track_status"].append(cn_status)
    annotations = report["annotations"]
    data["annotation_pieces"] = [
        _validate_piece(p,fragments,path["path_id"],origin) for p in annotations["pieces"]
    ]
    n_annot = Counter(p["track"] for p in data["annotation_pieces"])
    for track in annotations["tracks"]:
        status = track["status"]
        data["track_status"].append(dict(layer=track["track"], source=track.get("file"),
            status=status, overall_status=annotations["status"],
            projected_pieces=track.get("n_projected_pieces") if status == "Projected" else None,
            exact_chromosome_match=track.get("exact_chromosome_match"), error=track.get("error") or annotations.get("error")))
    # Each input track is normally imported once. Check totals for any successfully projected tracks.
    for name in set(n_annot) | {r["layer"] for r in data["track_status"] if r["status"]=="Projected"}:
        statuses = [r for r in data["track_status"] if r["layer"] == name and r["status"]=="Projected"]
        # Reports count projections by track name, even if a programmatic caller
        # supplies multiple files of the same track type.
        if not statuses or any(r["projected_pieces"] != n_annot[name] for r in statuses):
            raise ValueError("Annotation piece count differs from report track inventory.")

    section = report.get("classifier_features")
    overlaps = section["selected_path_overlaps"] if section else []
    if not overlaps:
        data["track_status"].append(dict(layer="Classifier feature intervals", source=None,
            status=section["status"] if section else "Not_requested", projected_pieces=None,
            error=section.get("error") if section else None))
    for overlap in overlaps:
        projection = overlap["projection"]
        if projection is not None:
            if (overlap["status"]!="Assessed" or projection["path_id"]!=path["path_id"]
                    or projection["path_length_bp"]!=path["length_bp"]
                    or projection["declared_cycles_origin"]!=origin
                    or projection["feature_id"]!=overlap["feature_id"]):
                raise ValueError("Classifier projection belongs to a different path, origin or feature.")
            for piece in projection["pieces"]:
                if piece["feature_id"]!=overlap["feature_id"]:
                    raise ValueError("Classifier piece does not match its feature ID.")
                data["classifier_pieces"].append(_validate_piece(piece,fragments,path["path_id"],origin))
        data["track_status"].append(dict(layer="Classifier feature intervals", source=overlap["feature"],
            status=overlap["status"], overall_status=section["status"],
            projected_pieces=len(projection["pieces"]) if projection is not None else None,
            error=overlap["error"]))
    data["junctions"] = _junction_rows(report,path,fragments)
    data["track_status"].extend([
        dict(layer="Graph junction checks", source=None, status=report["structure"]["status"],
             n_occurrences=len(data["junctions"]), error=None),
        dict(layer="BAM candidate scans", source=(report["reads"]["profile"] or {}).get("source_bam"),
             status=report["reads"]["status"],
             n_completed_unique_scans=(report["reads"]["profile"] or {}).get("totals",{}).get("n_completed"),
             error=report["reads"]["error"]),
    ])
    return data
