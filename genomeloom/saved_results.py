"""Read-only, bounded import of GenomeLoom candidate reports.

Only the graph enumeration is replayed. Saved evidence is checked for basic
internal consistency, not verified against the sequencing data. Embedded
filesystem paths are inert provenance; no BAM, index or archive extraction
is needed.
"""
from __future__ import annotations

import hashlib
import io
import json
import math
import re
import stat
import zipfile

from genomeloom.bam_reconstruction import (
    EvidenceSettings, Region, validate_regions, SCOPE as BAM_SCOPE, CLUSTER_SCOPE,
)
from genomeloom.reconstruction_engine import (
    SearchLimits, reconstruct, _strict_object, _invalid_constant, _json_bytes,
)

MAX_UPLOAD_BYTES = 64 * 1024**2
MAX_REPORT_BYTES = 32 * 1024**2
MAX_ARCHIVE_MEMBERS = 128
_REPORT_NAME = re.compile(
    r"(?:(?:expanded_)?report_\d+bp|reconstruction_report|"
    r"genomeloom_generated_candidates|exact_reconstruction|"
    r"live_automatic_reconstruction|original_replay|expanded_reconstruction)\.json\Z"
)
_DIGEST = re.compile(r"[0-9a-f]{64}\Z")
_CHROM = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.:-]{0,99}\Z")


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _check_upload(raw):
    _require(isinstance(raw, bytes) and 0 < len(raw) <= MAX_UPLOAD_BYTES,
             "Upload must be nonempty and at most 64 MiB.")


def _archive_members(archive):
    infos = archive.infolist()
    _require(len(infos) <= MAX_ARCHIVE_MEMBERS, "Too many archive members.")
    seen = set()
    reports = []
    for info in infos:
        name = info.orig_filename
        parts = name.rstrip("/").split("/")
        _require(name == info.filename and len(name) <= 512
                 and not any(p in ("", ".", "..") or ":" in p for p in parts)
                 and "\\" not in name
                 and not any(ord(c) < 32 or ord(c) == 127 for c in name)
                 and not stat.S_ISLNK(info.external_attr >> 16),
                 "Unsafe archive member name or type.")
        _require(name not in seen, "Duplicate archive member.")
        seen.add(name)
        if not info.is_dir() and _REPORT_NAME.fullmatch(parts[-1]):
            _require(0 < info.file_size <= MAX_REPORT_BYTES,
                     "A candidate report exceeds the 32 MiB limit or is empty.")
            _require(not (info.flag_bits & 1), "Encrypted reports are not supported.")
            reports.append(name)
    _require(reports, "No supported GenomeLoom reconstruction report in this ZIP.")
    def order(name):
        m = re.search(r"(\d+)bp\.json$", name)
        return (name[:m.start()] if m else name, int(m[1]) if m else -1, name)
    return sorted(reports, key=order)


def list_reports(raw, *, is_zip):
    """Return selectable names only. Do not decompress any member."""
    _check_upload(raw)
    if not is_zip:
        _require(len(raw) <= MAX_REPORT_BYTES, "JSON report exceeds 32 MiB.")
        return [None]
    try:
        with zipfile.ZipFile(io.BytesIO(raw)) as archive:
            return _archive_members(archive)
    except (zipfile.BadZipFile, OSError, UnicodeError) as exc:
        raise ValueError("Invalid ZIP archive.") from exc


def _report_bytes(raw, member):
    _check_upload(raw)
    if member is None:
        _require(len(raw) <= MAX_REPORT_BYTES, "JSON report exceeds 32 MiB.")
        return raw
    try:
        with zipfile.ZipFile(io.BytesIO(raw)) as archive:
            _require(member in _archive_members(archive), "Report member not found.")
            with archive.open(member) as f:
                data = f.read(MAX_REPORT_BYTES + 1)
            _require(len(data) == archive.getinfo(member).file_size
                     and len(data) <= MAX_REPORT_BYTES, "Invalid report size.")
            return data
    except (zipfile.BadZipFile, OSError, RuntimeError, NotImplementedError, UnicodeError) as exc:
        raise ValueError("Cannot read the selected ZIP member.") from exc


def _same(a, b):
    # JSON comparison also distinguishes booleans from integers.
    return _json_bytes(a) == _json_bytes(b)


def _inventory(rows, id_key, expected):
    _require(isinstance(rows, list) and len(rows) == len(expected),
             f"Saved {id_key} inventory differs from the graph.")
    found = {}
    for row in rows:
        key = row[id_key]
        _require(key in expected and key not in found, f"Invalid or duplicate {id_key}.")
        found[key] = row
    return found


def _count(v, *, minimum=0):
    _require(type(v) is int and minimum <= v <= 10**12, "Invalid saved evidence count.")
    return v


def _check_evidence(ev, graph):
    """Check graph-linked evidence rows; do not infer or certify read support."""
    _require(isinstance(ev, dict) and ev.get("schema_version") == 1
             and _same(ev["graph"], graph), "Saved BAM evidence graph differs.")
    settings = EvidenceSettings(**ev["settings"])
    settings.validate()
    regions = ev["regions"]
    _require(isinstance(regions, list) and 1 <= len(regions) <= 8,
             "Invalid saved region inventory.")
    plan = validate_regions([Region(**r) for r in regions])
    _require(all(isinstance(r.chrom, str) and _CHROM.fullmatch(r.chrom) for r in plan),
             "Invalid saved region chromosome.")
    segs = {s["id"]: s for s in graph["segments"]}
    edges = {j["id"]: j for j in graph["junctions"]}
    chains = {c["id"]: c for c in graph.get("chains", [])}
    _require(all(any(r.chrom == s["chrom"] and r.start0 <= s["start0"]
                     and s["end0"] <= r.end0 for r in plan) for s in segs.values()),
             "Graph segments fall outside the saved region plan.")
    for sid, row in _inventory(ev["segment_depth"], "segment_id", segs).items():
        s = segs[sid]
        _require(all(_same(row[k], s[k]) for k in ("chrom", "start0", "end0")),
                 "Saved depth coordinates differ from the graph.")
        bases = _count(row["matched_alignment_bases"])
        _count(row["n_distinct_read_keys"])
        depth = row["mean_matched_alignment_depth"]
        _require(type(depth) in (float, int) and math.isfinite(depth)
                 and math.isclose(depth, bases / (s["end0"] - s["start0"]),
                                  rel_tol=1e-9, abs_tol=1e-9),
                 "Saved segment depth does not match stored matched bases.")
    for jid, row in _inventory(ev["junction_evidence"], "junction_id", edges).items():
        j = edges[jid]
        _require(row["kind"] == j["kind"], "Saved junction kind differs from the graph.")
        for end in ("a", "b"):
            p = j[end]
            s = segs[p["segment"]]
            boundary = [s["chrom"], s["start0" if p["side"] == "L" else "end0"], p["side"]]
            _require(row[end + "_segment"] == p["segment"] and row[end + "_side"] == p["side"]
                     and _same(row["boundary_" + end], boundary),
                     "Saved junction geometry differs from the graph.")
        _count(row["n_distinct_read_keys"], minimum=settings.min_variant_read_keys
               if j["kind"] == "variant" else settings.min_reference_read_keys)
    for cid, row in _inventory(ev["chain_evidence"], "chain_id", chains).items():
        c = chains[cid]
        _require(all(_same(row[k], c[k]) for k in ("segments", "junctions"))
                 and _same(row["n_transitions"], len(c["junctions"])),
                 "Saved ordered-chain geometry differs from the graph.")
        _count(row["n_distinct_read_keys"], minimum=1)
    _require(ev["scope"] == (CLUSTER_SCOPE if settings.breakpoint_tolerance_bp else BAM_SCOPE),
             "Unsupported BAM evidence scope.")
    if settings.breakpoint_tolerance_bp:
        _require(ev["breakpoint_clustering"]["tolerance_bp"] == settings.breakpoint_tolerance_bp,
                 "Saved breakpoint tolerance differs from evidence settings.")
    else:
        _require("breakpoint_clustering" not in ev, "Unexpected breakpoint clusters in exact mode.")
    return settings


def load_report(raw, member=None):
    """Replay the selected candidate graph and check stored evidence geometry.

    Additional saved metadata is retained for download, not interpreted as
    independently verified discovery, dosage, read support or biological truth.
    """
    data = _report_bytes(raw, member)
    try:
        report = json.loads(data.decode("utf-8-sig"), object_pairs_hook=_strict_object,
                            parse_constant=_invalid_constant)
        _require(isinstance(report, dict), "Expected a GenomeLoom candidate report.")
        # Fail on non-finite numbers (including exponent overflow) anywhere.
        _json_bytes(report)
        graph = report["source_graph"]
        raw_hash = report["source_raw_sha256"]
        _require(raw_hash is None or isinstance(raw_hash, str) and _DIGEST.fullmatch(raw_hash),
                 "Invalid saved graph source digest.")
        limits = SearchLimits(**report["limits"])
        replay = reconstruct(graph, limits, raw_sha256=raw_hash)
        for key, value in replay.items():
            if key != "scope":
                _require(key in report and _same(report[key], value),
                         "Saved report failed exact graph replay: " + key)
        if "bam_evidence" in report:
            ev = report["bam_evidence"]
            settings = _check_evidence(ev, graph)
            _require(report["candidate_engine_scope"] == replay["scope"]
                     and report["scope"] == ev["scope"] + " Circular candidates are generated by bounded oriented-walk enumeration, not a physical ecDNA classification.",
                     "Unsupported candidate report scope.")
            if member:
                m = re.search(r"report_(\d+)bp\.json$", member)
                _require(m is None or int(m[1]) == settings.breakpoint_tolerance_bp,
                         "Archive scenario name differs from saved tolerance.")
        else:
            _require(report["scope"] == replay["scope"], "Unsupported candidate report scope.")
        return report
    except (KeyError, TypeError, AttributeError, IndexError, UnicodeError, RecursionError, OverflowError) as exc:
        raise ValueError("Invalid or unsupported GenomeLoom reconstruction report.") from exc


def selection_token(raw, member):
    return hashlib.sha256(raw + b"\0" + (member or "").encode("utf-8")).hexdigest()
