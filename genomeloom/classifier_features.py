"""Import feature-specific AmpliconClassifier BED and tabular outputs.

BEDs define reference intervals, not a reconstruction. Metadata is retained as
reported strings; feature-to-path overlap is spatial only. Formats:
https://github.com/AmpliconSuite/AmpliconClassifier#3-outputs
"""
from __future__ import annotations

import csv
from collections import defaultdict
from hashlib import sha256
import io
from pathlib import Path
import re

from genomeloom.classifier_profiles import parse_profiles
from genomeloom.path_annotations import Feature, project_features

SCOPE = (
    "External classifier-defined reference intervals and reported feature metadata. "
    "Path overlap is coordinate overlap only, not a classifier assignment of a path, "
    "physical ecDNA localization, a new classification, or proof of gene integrity. "
    "Unknown or missing records do not establish ecDNA absence. Input pairing is user-attested."
)
_LIMIT = 20 * 1024 * 1024
_BED_SUFFIX = "_intervals.bed"
_SUFFIXES = {
    "basic_properties": "_feature_basic_properties.tsv",
    "complexity": "_feature_complexity.tsv",
    "genes": "_gene_list.tsv",
    "context": "_ecDNA_context_calls.tsv",
    "graph_links": "_features_to_graph.txt",
}


def _leaf(value, label):
    if (not isinstance(value, str) or not value.strip() or value != value.strip()
            or value in {".", ".."} or any(x in value for x in ("/", "\\", "\0", "\n", "\r", "\t"))):
        raise ValueError(f"{label} must be a nonempty filename component.")
    return value


def _read(path):
    with path.open("rb") as f:
        raw = f.read(_LIMIT + 1)
    if len(raw) > _LIMIT:
        raise ValueError(f"{path.name} exceeds the 20 MiB per-file limit.")
    return raw.decode("utf-8-sig"), dict(file=path.name, bytes=len(raw), raw_file_sha256=sha256(raw).hexdigest())


def parse_feature_bed(text):
    """Retain each original BED row, including duplicate/overlapping intervals."""
    intervals = []
    for line, raw in enumerate(text.removeprefix("\ufeff").splitlines(), 1):
        if not raw.strip() or raw.lstrip().startswith("#"):
            continue
        if raw.startswith(("track ", "browser ")):
            continue
        fields = raw.split("\t")
        if len(fields) < 3:
            raise ValueError(f"BED line {line}: expected at least three tab-separated fields.")
        chrom = fields[0]
        try:
            a, b = int(fields[1]), int(fields[2])
        except ValueError as exc:
            raise ValueError(f"BED line {line}: invalid coordinates.") from exc
        if not chrom or any(c.isspace() for c in chrom) or a < 0 or b <= a:
            raise ValueError(f"BED line {line}: invalid chromosome or nonpositive interval.")
        intervals.append(dict(source_line=line, chrom=chrom, start0=a, end0=b,
                              length_bp=b-a, raw_fields=fields))
    return intervals


def union_bp(intervals):
    """Union length of (chromosome, start, end) half-open intervals."""
    groups = defaultdict(list)
    for chrom, a, b in intervals:
        groups[chrom].append((a, b))
    total = 0
    for group in groups.values():
        end = None
        for a, b in sorted(group):
            if end is None or a >= end:
                total += b-a
                end = b
            elif b > end:
                total += b-end
                end = b
    return total


def _table(text, kind):
    """Return original row fields and physical line numbers for documented schemas."""
    r = csv.reader(io.StringIO(text, newline=""), delimiter="\t", strict=True)
    records = []
    try:
        if kind in {"context", "graph_links"}:
            columns = (["feature_ID", "context"] if kind == "context"
                       else ["reported_bed_path", "reported_graph_path"])
        else:
            columns = next((row for row in r if row), None)
            if not columns or any(not c.strip() for c in columns) or len(set(columns)) != len(columns):
                raise ValueError("Missing header or blank/duplicate column.")
            if kind == "basic_properties":
                required = {"feature_ID"}
            elif kind == "genes":
                required = {"sample_name", "amplicon_number", "feature", "gene"}
            else:
                # The observed AC 2.0.1 output uses sample/amplicon, whereas
                # documented schemas also use sample_name/amplicon_number.
                alternatives = [pair for pair in (("sample", "amplicon"),
                                                  ("sample_name", "amplicon_number"))
                                if set(pair) <= set(columns)]
                if len(alternatives) != 1:
                    raise ValueError("Expected one supported complexity sample/amplicon key pair.")
                required = {*alternatives[0], "feature"}
            if not required <= set(columns):
                raise ValueError("Missing required columns: " + ", ".join(sorted(required-set(columns))))
        for cells in r:
            if not cells:
                continue
            if len(cells) != len(columns):
                raise ValueError(f"Wrong field count on line {r.line_num}.")
            records.append(dict(source_line=r.line_num, reported_row=dict(zip(columns, cells))))
    except csv.Error as exc:
        raise ValueError(f"Malformed table near line {r.line_num}: {exc}") from exc
    return columns, records


def _basename(value):
    # Retain original paths; never follow a path supplied inside a table.
    return value.replace("\\", "/").rsplit("/", 1)[-1]


def _match(row, kind, sample, amplicon, feature, bed_name):
    if kind in {"basic_properties", "context"}:
        return row["feature_ID"] == f"{sample}_{amplicon}_{feature}"
    if kind == "graph_links":
        return _basename(row["reported_bed_path"]) == bed_name
    if kind == "genes" or {"sample_name", "amplicon_number"} <= set(row):
        return (row["sample_name"], row["amplicon_number"], row["feature"]) == (sample, amplicon, feature)
    return (row["sample"], row["amplicon"], row["feature"]) == (sample, amplicon, feature)


def load_feature_run(directory, *, prefix, sample, amplicon, assembly,
                     confirmed, classifier_version=None, graph_name=None):
    """Read one explicitly paired run and exact declared sample/amplicon.

    Inventory is the matching BED files, not a count of physical molecules.
    Missing/ambiguous/malformed optional metadata is explicit. No arbitrary
    paths from source tables are opened. Exact filename matches alone cannot
    establish input pairing. Other sample records are not exported.
    """
    prefix = _leaf(prefix, "Run prefix")
    sample = _leaf(sample, "Sample")
    amplicon = _leaf(amplicon, "Amplicon")
    if not re.fullmatch(r"amplicon[0-9]+", amplicon):
        raise ValueError("Use literal amplicon index, e.g. amplicon3.")
    if assembly not in {"GRCh37", "GRCh38"} or not confirmed:
        raise ValueError("Declare the shared reference assembly and confirm input pairing.")
    root = Path(directory).expanduser()
    profile_path = root / (prefix + "_amplicon_classification_profiles.tsv")
    text, profile_source = _read(profile_path)
    _, profiles = parse_profiles(text)
    matches = [(line, row) for line, row in profiles
               if (row["sample_name"], row["amplicon_number"]) == (sample, amplicon)]
    if len(matches) != 1:
        raise ValueError(f"Expected one exact classification profile match; found {len(matches)}.")
    profile_line, profile_row = matches[0]
    bed_root = root / (prefix + "_classification_bed_files")
    name_prefix = f"{sample}_{amplicon}_"
    candidates = sorted(p for p in bed_root.iterdir()
                        if p.is_file() and p.name.startswith(name_prefix)
                        and p.name.endswith(_BED_SUFFIX))
    if not candidates:
        raise ValueError("No matching feature BED files found; absence is not a classification.")
    sources = {}
    records = {}
    for kind, suffix in _SUFFIXES.items():
        path = root / (prefix + suffix)
        info = dict(file=path.name, status="Not_available", error=None,
                    raw_file_sha256=None, bytes=None, columns=[], n_records=None)
        try:
            text, source = _read(path)
            info.update(source)
            columns, rows = _table(text, kind)
            info.update(status="Parsed", columns=columns, n_records=len(rows))
            records[kind] = rows
        except FileNotFoundError:
            pass
        except (OSError, UnicodeError, ValueError) as exc:
            info.update(status="Not_assessed", error=str(exc))
        sources[kind] = info
    features = []
    for path in candidates:
        feature = path.name[len(name_prefix):-len(_BED_SUFFIX)]
        if not feature:
            raise ValueError(f"Missing feature identifier in {path.name}.")
        bed = dict(file=path.name, status="Not_assessed", raw_file_sha256=None, bytes=None, error=None)
        intervals = []
        try:
            text, source = _read(path)
            bed.update(source)
            intervals = parse_feature_bed(text)
            bed["status"] = "Parsed" if intervals else "No_intervals"
        except (OSError, UnicodeError, ValueError) as exc:
            bed["error"] = str(exc)
        meta = {}
        for kind, info in sources.items():
            rows = ([r for r in records[kind]
                     if _match(r["reported_row"], kind, sample, amplicon, feature, path.name)]
                    if info["status"] == "Parsed" else [])
            if info["status"] != "Parsed":
                status = info["status"]
            elif not rows:
                status = "No_matching_record"
            elif len(rows) > 1 and kind in {"basic_properties", "complexity", "context"}:
                status = "Ambiguous_match"
            else:
                status = "Matched"
            meta[kind] = dict(status=status, rows=rows)
            if kind == "graph_links":
                for row in rows:
                    row["declared_graph_basename_matches"] = (
                        _basename(row["reported_row"]["reported_graph_path"]) == graph_name
                        if graph_name is not None else None)
        assessed = bed["status"] != "Not_assessed"
        features.append(dict(feature=feature, feature_id=name_prefix+feature, bed=bed,
                             intervals=intervals, metadata=meta,
                             n_intervals=len(intervals) if assessed else None,
                             chromosomes=sorted({r["chrom"] for r in intervals}),
                             summed_interval_bp=sum(r["length_bp"] for r in intervals) if assessed else None,
                             unique_reference_bp=union_bp((r["chrom"],r["start0"],r["end0"])
                                                          for r in intervals) if assessed else None))
    return dict(schema_version=1, scope=SCOPE, declared_sample=sample,
                declared_amplicon=amplicon, declared_assembly=assembly,
                declared_classifier_version=classifier_version, declared_graph_name=graph_name,
                run_prefix=prefix, pairing_confirmed=True, bed_coordinate_system="0-based half-open",
                profile=dict(**profile_source, source_line=profile_line, reported_row=profile_row,
                             n_matches=len(matches)),
                metadata_sources=sources, features=features)


def project_classifier_feature(feature, path, *, origin, path_assembly, feature_assembly):
    """Project one BED feature spatially; deduplicate unions across overlapping BED rows."""
    if feature["bed"]["status"] not in {"Parsed", "No_intervals"}:
        raise ValueError("Feature BED was not assessed.")
    inputs = tuple(Feature(record_key=f'{feature["feature_id"]}:{row["source_line"]}',
                           track="Classifier feature intervals", feature_id=feature["feature_id"],
                           feature_name=feature["feature"], feature_type="Classifier BED interval",
                           chrom=row["chrom"], start=row["start0"], end=row["end0"],
                           strand=".", source_line=row["source_line"])
                   for row in feature["intervals"])
    fragments, pieces, _ = project_features(path, inputs, origin=origin,
                                             path_assembly=path_assembly,
                                             annotation_assembly=feature_assembly)
    unique = union_bp((p["chrom"],p["overlap_start0"],p["overlap_end0"]) for p in pieces)
    along = union_bp(("path",p["path_start0"],p["path_end0"]) for p in pieces)
    ref = feature["unique_reference_bp"]
    return dict(scope=SCOPE, path_id=path.id, feature_id=feature["feature_id"],
                declared_cycles_origin=origin, path_length_bp=path.length_bp,
                feature_reference_bp=ref, unique_reference_overlap_bp=unique,
                feature_reference_fraction=unique/ref if ref else None,
                path_occurrence_overlap_bp=along,
                path_overlap_fraction=along/path.length_bp if path.length_bp else None,
                fragments=fragments, pieces=pieces)
