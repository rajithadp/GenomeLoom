"""Caller-independent snapshots of reported architecture, with native provenance.

This layer describes ordered traversals, not alignment or graph evidence. It
does not invent graphs, infer specimen/assembly/origin, compare abundance
between callers, or rank candidate architectures.
"""
from __future__ import annotations

from hashlib import sha256
from pathlib import Path

from genomeloom.amplicons import parse_cycles
from genomeloom.architecture_compare import (
    Span, canonical_path, breakpoint_occurrences, normalize_spans,
    MAX_FRAGMENTS, ASSEMBLIES,
)
from genomeloom.decoil_import import import_decoil, MAX_BYTES, MAX_ROWS
from genomeloom.path_annotations import ORIGINS as INCLUSIVE_ORIGINS

HALF_OPEN_ORIGINS = ("0-based half-open", "1-based half-open")
ORIGIN_STATES = ("Unresolved", "Exploratory assumption", "User-attested origin")
CYCLES_CALLERS = ("AmpliconArchitect", "CoRAL")
SCOPE = (
    "Caller-reported ordered architecture, not a reconstruction, biological "
    "classification or verified specimen pairing. Declared coordinate conventions "
    "are not inferred or independently verified. Abundance is caller-native "
    "and is not comparable across callers by this layer."
)


def _coordinate_declaration(origin, status, permitted, evidence):
    if status not in ORIGIN_STATES:
        raise ValueError("Select an explicit coordinate declaration status.")
    if origin is None:
        if status != "Unresolved":
            raise ValueError("An origin must be supplied for a declared convention.")
    elif origin not in permitted or status == "Unresolved":
        raise ValueError("Select a supported origin and non-unresolved status explicitly.")
    if status == "User-attested origin" and not (evidence and evidence.strip()):
        raise ValueError("A user-attested origin requires a provenance note.")
    return dict(origin=origin, status=status, evidence_note=evidence,
                normalized_convention="0-based half-open" if origin is not None else None)


def _inventory(caller, assembly, sample, coordinate, source):
    if assembly is not None and assembly not in ASSEMBLIES:
        raise ValueError("Use a supported assembly or leave it unresolved.")
    if sample is not None and not sample.strip():
        raise ValueError("Sample declaration must be nonempty or unresolved.")
    return dict(schema_version=1, scope=SCOPE, declared_caller=caller,
                declared_assembly=assembly, declared_sample=sample,
                coordinate_declaration=coordinate, source=source,
                paths=[], n_paths=0, n_fragment_occurrences=0)


def _span_row(span):
    return dict(chrom=span.chrom, start0=span.start0, end0=span.end0,
                orientation=span.orientation, length_bp=span.length)


def _endpoint_row(endpoint):
    return dict(chrom=endpoint[0], boundary0=endpoint[1], retained_side=endpoint[2])


def _path_geometry(occurrences, circular, length, origin):
    """Retain ordered normalized occurrences and separately merged/canonical spans."""
    if len(occurrences) > MAX_FRAGMENTS:
        raise ValueError("Path exceeds the unified fragment occurrence limit.")
    # Unresolved coordinates remain native; no unlabelled normalization.
    if origin is None:
        return None
    one_based = origin.startswith("1-based ")
    inclusive = origin in INCLUSIVE_ORIGINS
    normalized, spans = [], []
    offset = 0
    for occ in occurrences:
        start = occ["source_start"] - int(one_based)
        end = occ["source_end"] - int(one_based) + int(inclusive)
        chrom, strand = occ["chrom"], occ["orientation"]
        if (start < 0 or end <= start or not chrom or any(c.isspace() for c in chrom)
                or strand not in ("+", "-")):
            raise ValueError("Invalid source interval under the declared convention.")
        span = Span(chrom, start, end, strand)
        spans.append(span)
        normalized.append(dict(occurrence=occ["occurrence"], chrom=chrom,
            reference_start0=start, reference_end0=end, orientation=strand,
            path_start0=offset, path_end0=offset + span.length))
        offset += span.length
    if offset != length:
        raise ValueError("Normalized geometry changes native traversal length.")
    blocks = normalize_spans(spans, circular, expected_length=length)
    canon = canonical_path(blocks, circular)
    junctions = breakpoint_occurrences(blocks, circular)
    return dict(ordered_occurrences=normalized,
                normalized_blocks=[_span_row(s) for s in blocks],
                canonical_blocks=[_span_row(s) for s in canon],
                oriented_junctions=[dict(A=_endpoint_row(a), B=_endpoint_row(b),
                    occurrences=count) for (a, b), count in sorted(junctions.items())])


def _add_path(inventory, path_id, circular, occurrences, length, abundance, native):
    if inventory["n_fragment_occurrences"] + len(occurrences) > MAX_ROWS:
        raise ValueError("Unified inventory exceeds the total fragment occurrence limit.")
    if not occurrences or len(occurrences) > MAX_FRAGMENTS:
        raise ValueError("Invalid fragment occurrence count.")
    geometry = _path_geometry(occurrences, circular, length,
                              inventory["coordinate_declaration"]["origin"])
    inventory["paths"].append(dict(record_id=str(path_id), native_id=path_id,
        reported_topology="Cyclic" if circular else "Linear", circular=circular,
        traversal_length_bp=length, n_fragment_occurrences=len(occurrences),
        native_occurrences=occurrences, abundance=abundance, native_metadata=native,
        geometry=geometry))
    inventory["n_paths"] += 1
    inventory["n_fragment_occurrences"] += len(occurrences)


def build_cycles_inventory(raw: bytes, *, caller, file_name="cycles.txt",
                           assembly=None, sample=None, origin=None,
                           origin_status="Unresolved", evidence_note=None):
    """Adapt AA-compatible cycles text without changing its native parser."""
    if caller not in CYCLES_CALLERS:
        raise ValueError("Declare AmpliconArchitect or CoRAL for the cycles format.")
    if len(raw) > MAX_BYTES:
        raise ValueError("Cycles file exceeds the byte limit.")
    coordinate = _coordinate_declaration(origin, origin_status,
                                         INCLUSIVE_ORIGINS, evidence_note)
    text = raw.decode("utf-8-sig")
    parsed = parse_cycles(text, source=caller, assembly=assembly or "Unspecified")
    # Keep raw source text and raw serialized copy-count value. No numerical
    # value from this field affects geometry or equivalence.
    source = dict(format="AA-compatible cycles text", file=file_name,
        raw_file_sha256=sha256(raw).hexdigest(), bytes=len(raw),
        raw_text=raw.decode("utf-8"), original_path_constraints=list(parsed.path_constraints))
    inventory = _inventory(caller, assembly, sample, coordinate, source)
    records, segment_lines = {}, {}
    for line_no, line in enumerate(text.splitlines(), 1):
        stripped = line.strip()
        if stripped.startswith(("Segment ", "Segment\t")):
            segment_lines[int(stripped.split()[1])] = line_no
        elif stripped.startswith(("Cycle=", "Path=")):
            record_type = stripped.partition("=")[0]
            fields = {}
            for entry in stripped.split(";"):
                if not entry.strip():
                    continue
                key, _, value = entry.partition("=")
                fields[key.strip()] = value.strip()
            records[int(fields[record_type])] = (line_no, record_type, fields)
    for path in parsed.paths:
        line, record_type, fields = records[path.id]
        if record_type != path.source_record_type:
            raise ValueError("Native cycles record type replay mismatch.")
        occurrences = [
            dict(occurrence=i, fragment_id=str(f.segment.id), native_segment_id=f.segment.id,
                source_line=segment_lines[f.segment.id], chrom=f.segment.chrom,
                source_start=f.segment.start, source_end=f.segment.end,
                orientation=f.orientation)
            for i, f in enumerate(path.fragments, 1)
        ]
        abundance = dict(kind="Reported path copy count", raw_values=[fields["Copy_count"]],
                         parsed_copy_count=path.copy_count)
        native = dict(source_line=line, source_record_type=record_type, raw_fields=fields,
                      original_tokens=list(path.source_tokens),
                      linear_path_rotated=path.linear_path_rotated)
        _add_path(inventory, path.id, path.circular, occurrences,
                  path.length_bp, abundance, native)
    return inventory


def build_decoil_inventory(raw: bytes, *, file_name="reconstruct.bed",
                           summary_raw=None, summary_name="summary.txt",
                           assembly=None, sample=None, origin=None,
                           origin_status="Unresolved", evidence_note=None):
    """Adapt Decoil data directly; never manufacture a cycles file or copy count."""
    coordinate = _coordinate_declaration(origin, origin_status, HALF_OPEN_ORIGINS, evidence_note)
    native = import_decoil(raw, bed_name=file_name, summary_raw=summary_raw,
                           summary_name=summary_name)
    source = dict(format="Decoil reconstruction TSV",
                  reconstruction_source=native["reconstruction_source"],
                  summary_source=native["summary_source"],
                  summary_only_ids=native["summary_only_ids"])
    inventory = _inventory("Decoil", assembly, sample, coordinate, source)
    for path in native["paths"]:
        occ = []
        for f in path["fragments"]:
            row = f["raw_fields"]
            occ.append(dict(occurrence=f["occurrence"], fragment_id=row["fragment_id"],
                source_line=f["source_line"], chrom=row["#chr"], source_start=f["start"],
                source_end=f["end"], orientation=row["strand"], raw_fields=row))
        abundance = dict(kind="Reported estimated proportions",
                         raw_values=path["reported_proportion_values"],
                         fragment_coverage_raw=[f["raw_fields"]["coverage"] for f in occ],
                         consistency_status=path["fragment_proportion_status"],
                         summary_consistency_status=path["summary_proportion_status"])
        native_meta = {key: path[key] for key in ("reported_structure",
            "summary_status", "summary_matches", "summary_size_status")}
        _add_path(inventory, path["circ_id"], True, occ, path["end_minus_start_bp"],
                  abundance, native_meta)
    return inventory


def read_source(path):
    """Bounded raw read for a selected input; no discovery or writeback."""
    with Path(path).expanduser().open("rb") as handle:
        raw = handle.read(MAX_BYTES + 1)
    if len(raw) > MAX_BYTES:
        raise ValueError("Source file exceeds the byte limit.")
    return raw
