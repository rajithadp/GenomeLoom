"""Compose existing classifier feature import and path overlap into one report.

The selected profile path supplies a deterministic sibling run prefix. No
filesystem search, classifier execution, or path classification is performed.
"""
from __future__ import annotations

from pathlib import Path

from genomeloom.classifier_features import SCOPE, load_feature_run, project_classifier_feature

PROFILE_SUFFIX = "_amplicon_classification_profiles.tsv"


def build_feature_section(profile_file, classifier, path, *, origin, assembly, graph_name):
    section = dict(scope=SCOPE, status="Not_assessed", error=None,
                   warnings=[], feature_run=None, selected_path_overlaps=[])
    if not profile_file or classifier.get("status") != "Matched":
        section["error"] = "Feature import requires a successfully matched external classification profile."
        return section

    profile_path = Path(profile_file).expanduser()
    if not profile_path.name.endswith(PROFILE_SUFFIX):
        section["error"] = "Use the original named *_amplicon_classification_profiles.tsv to locate sibling feature outputs."
        return section
    prefix = profile_path.name[:-len(PROFILE_SUFFIX)]
    try:
        run = load_feature_run(
            profile_path.parent, prefix=prefix, sample=classifier["declared_sample"],
            amplicon=classifier["declared_amplicon_number"], assembly=assembly,
            confirmed=classifier["pairing_confirmed"],
            classifier_version=classifier["declared_classifier_version"], graph_name=graph_name,
        )
        # The same bytes must identify both snapshots. The file may have
        # changed between the amplicon-level import and the feature import.
        profile = run["profile"]
        if (profile["raw_file_sha256"] != classifier["raw_file_sha256"]
                or profile["source_line"] != classifier["source_line"]
                or profile["reported_row"] != classifier["reported_row"]):
            raise ValueError("Classification profile changed between imports. Regenerate the report.")
    except (OSError, UnicodeError, ValueError) as exc:
        section["error"] = str(exc)
        return section

    section["feature_run"] = run
    section["status"] = "Imported"
    if any(s["status"] != "Parsed" for s in run["metadata_sources"].values()):
        section["status"] = "Partially_assessed"
    for feature in run["features"]:
        overlap = dict(feature_id=feature["feature_id"], feature=feature["feature"],
                       status="Not_assessed", error=None, projection=None)
        if feature["bed"]["status"] == "Not_assessed":
            section["status"] = "Partially_assessed"
            overlap["error"] = feature["bed"]["error"]
        if any(m["status"] == "Ambiguous_match" for m in feature["metadata"].values()):
            section["status"] = "Partially_assessed"
        if any(row.get("declared_graph_basename_matches") is False
               for row in feature["metadata"]["graph_links"]["rows"]):
            section["warnings"].append(
                f"{feature['feature_id']}: reported graph basename differs from the declared graph; review pairing."
            )
        if feature["bed"]["status"] == "Not_assessed":
            pass
        elif path is None:
            overlap["status"] = "No_reported_paths"
        elif origin is None:
            overlap["status"] = "Origin_not_declared"
        else:
            try:
                projected = project_classifier_feature(feature, path, origin=origin,
                    path_assembly=assembly, feature_assembly=run["declared_assembly"])
            except (ValueError, OverflowError) as exc:
                overlap["error"] = str(exc)
                section["status"] = "Partially_assessed"
            else:
                overlap.update(status="Assessed", projection=projected)
        section["selected_path_overlaps"].append(overlap)
    return section


def feature_report_tables(section):
    """JSON is authoritative; TSVs preserve row data plus explicit statuses.

    All matched metadata records are retained, including duplicates. Nested
    raw fields remain structured so column names cannot collide with provenance.
    """
    names = ("classifier_feature_assessment", "classifier_feature_inventory",
             "classifier_feature_intervals", "classifier_feature_metadata_sources",
             "classifier_feature_metadata", "classifier_feature_path_summary",
             "classifier_feature_path_pieces")
    tables = {name: [] for name in names}
    if not section:
        return tables
    tables[names[0]] = [{k: section[k] for k in ("status", "scope", "error", "warnings")}]
    run = section["feature_run"]
    if not run:
        return tables
    tables[names[3]] = [dict(table=kind, **source)
                       for kind, source in run["metadata_sources"].items()]
    for f in run["features"]:
        fid = f["feature_id"]
        tables[names[1]].append(dict(
            feature_id=fid, feature=f["feature"], bed_file=f["bed"]["file"],
            bed_status=f["bed"]["status"], bed_error=f["bed"]["error"],
            bed_sha256=f["bed"]["raw_file_sha256"], bed_bytes=f["bed"]["bytes"],
            chromosomes=f["chromosomes"], n_intervals=f["n_intervals"],
            summed_interval_bp=f["summed_interval_bp"], unique_reference_bp=f["unique_reference_bp"],
            metadata_statuses={kind: meta["status"] for kind, meta in f["metadata"].items()},
        ))
        tables[names[2]].extend(dict(feature_id=fid, **row) for row in f["intervals"])
        for kind, meta in f["metadata"].items():
            # No matching row is not a negative classification.
            for row in meta["rows"] or [dict(source_line=None, reported_row=None)]:
                tables[names[4]].append(dict(feature_id=fid, table=kind, status=meta["status"],
                                           source_file=run["metadata_sources"][kind]["file"], **row))
    for overlap in section["selected_path_overlaps"]:
        projection = overlap["projection"] or {}
        metrics = ("path_id", "declared_cycles_origin", "path_length_bp", "feature_reference_bp",
                   "unique_reference_overlap_bp", "feature_reference_fraction",
                   "path_occurrence_overlap_bp", "path_overlap_fraction")
        tables[names[5]].append(dict(
            feature_id=overlap["feature_id"], feature=overlap["feature"], status=overlap["status"],
            error=overlap["error"], **{key: projection.get(key) for key in metrics}))
        tables[names[6]].extend(projection.get("pieces", []))
    return tables
