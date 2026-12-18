"""Loss-preserving import of Decoil reconstruction and optional summary TSVs.

No AA cycle conversion, coordinate-origin inference, or new classification.
The example format is documented at https://github.com/madagiurgiu25/decoil-pre
and the published visualization example is Zenodo record 10679429.
"""
from __future__ import annotations

import csv
from collections import defaultdict
from decimal import Decimal, InvalidOperation
from hashlib import sha256
import io
from pathlib import Path
import re

BED_COLUMNS = ("#chr", "start", "end", "circ_id", "fragment_id", "strand",
               "coverage", "estimated_proportions")
SUMMARY_COLUMNS = ("circ_id", "chr_origin", "size(MB)", "label", "topology_idx",
                   "topology_name", "estimated_proportions")
MAX_BYTES = 20 * 1024**2
MAX_ROWS = 100000
SCOPE = (
    "Imported Decoil-reported circular candidates and raw metadata only. "
    "Lengths use end minus start; the coordinate origin is unresolved. "
    "The input may be a filtered subset. Estimated proportions and coverage "
    "are not AA path copy counts. No independent classification, graph "
    "reconstruction, specimen verification, or biological validation."
)


def _table(raw: bytes, required, file):
    if len(raw) > MAX_BYTES:
        raise ValueError(f"{file}: input exceeds byte limit.")
    try:
        reader = csv.reader(io.StringIO(raw.decode("utf-8-sig"), newline=""),
                            delimiter="\t", strict=True)
        header = next((row for row in reader if row), [])
        if (len(set(header)) != len(header) or any(not x.strip() for x in header)
                or not set(required).issubset(header)):
            raise ValueError(f"{file}: missing required or duplicate/blank TSV columns.")
        records = []
        for cells in reader:
            if not cells:
                continue
            if len(cells) != len(header):
                raise ValueError(f"{file}:{reader.line_num}: wrong field count.")
            record = dict(zip(header, cells))
            if not record["circ_id"].strip():
                raise ValueError(f"{file}:{reader.line_num}: empty circular ID.")
            records.append(dict(source_line=reader.line_num, raw_fields=record))
            if len(records) > MAX_ROWS:
                raise ValueError(f"{file}: input exceeds row limit.")
    except (UnicodeError, csv.Error) as exc:
        raise ValueError(f"{file}: invalid UTF-8 TSV.") from exc
    return dict(file=file, raw_file_sha256=sha256(raw).hexdigest(),
                bytes=len(raw), columns=header, rows=records)


def _coordinate(value, where):
    # Bound decimal digits before integer conversion.
    if not re.fullmatch(r"[0-9]{1,15}", value):
        raise ValueError(f"{where}: invalid nonnegative coordinate.")
    return int(value)


def _number(value, where):
    try:
        number = Decimal(value)
    except InvalidOperation as exc:
        raise ValueError(f"{where}: invalid reported number.") from exc
    if not number.is_finite() or number < 0:
        raise ValueError(f"{where}: expected finite nonnegative number.")
    return number


def import_decoil(bed_raw: bytes, *, bed_name="reconstruct.bed",
                  summary_raw: bytes | None = None, summary_name="summary.txt"):
    """Return a JSON-safe, ordered inventory, with optional exact-ID summary match.

    Treat fragment IDs (including compound IDs) as opaque strings. Keep original
    row order and all occurrences, including repeated or interleaved rows.
    Header-only BEDs are valid empty inventories, not evidence of ecDNA absence.
    Missing/duplicate summary matches never silently select a record.
    """
    bed = _table(bed_raw, BED_COLUMNS, bed_name)
    summary = (_table(summary_raw, SUMMARY_COLUMNS, summary_name)
               if summary_raw is not None else None)
    paths = {}
    metadata = defaultdict(list)
    if summary is not None:
        for record in summary["rows"]:
            raw = record["raw_fields"]
            where = f'{summary_name}:{record["source_line"]}'
            _number(raw["size(MB)"], where)
            _number(raw["estimated_proportions"], where)
            metadata[raw["circ_id"]].append(record)
    for record in bed["rows"]:
        raw = record["raw_fields"]
        where = f'{bed_name}:{record["source_line"]}'
        start, end = (_coordinate(raw[key], where) for key in ("start", "end"))
        if (not raw["#chr"].strip() or not raw["fragment_id"].strip()
                or raw["strand"] not in ("+", "-") or end <= start):
            raise ValueError(f"{where}: invalid fragment interval, ID or strand.")
        _number(raw["coverage"], where)
        _number(raw["estimated_proportions"], where)
        path = paths.setdefault(raw["circ_id"], dict(
            circ_id=raw["circ_id"], reported_structure="Circular candidate",
            fragments=[], end_minus_start_bp=0))
        length = end - start
        path["fragments"].append(dict(
            occurrence=len(path["fragments"]) + 1,
            source_line=record["source_line"],
            raw_fields=raw, start=start, end=end,
            end_minus_start_bp=length))
        path["end_minus_start_bp"] += length

    for circ_id, path in paths.items():
        matches = metadata[circ_id]
        fragments = path["fragments"]
        prop_values = list(dict.fromkeys(row["raw_fields"]["estimated_proportions"]
                                         for row in fragments))
        numeric_props = {Decimal(value) for value in prop_values}
        path.update(
            n_fragment_occurrences=len(fragments),
            reported_proportion_values=prop_values,
            fragment_proportion_status=("Consistent_numeric_value" if len(numeric_props) == 1
                                        else "Conflicting_numeric_values"),
            summary_status=("Not_supplied" if summary is None else
                            "No_matching_record" if not matches else
                            "Ambiguous_match" if len(matches) > 1 else "Matched"),
            summary_matches=matches,
            summary_size_status="Not_assessed",
            summary_proportion_status="Not_assessed")
        if len(matches) == 1:
            raw = matches[0]["raw_fields"]
            # Exact decimal comparison, not rounded floating-point equality.
            size_mb = Decimal(path["end_minus_start_bp"]) / Decimal(1000000)
            path["summary_size_status"] = ("Exact_end_minus_start" if
                Decimal(raw["size(MB)"]) == size_mb else "Different_end_minus_start")
            path["summary_proportion_status"] = ("Consistent_numeric_value" if
                numeric_props == {Decimal(raw["estimated_proportions"])} else
                "Conflicting_numeric_values")

    return dict(schema_version=1, caller="Decoil", scope=SCOPE,
                coordinate_origin="Unresolved", length_accounting="end_minus_start",
                reconstruction_source=bed, summary_source=summary,
                n_reconstructions=len(paths), n_fragment_occurrences=len(bed["rows"]),
                paths=list(paths.values()),
                summary_only_ids=[key for key in metadata if key not in paths])


def _read_bounded(path):
    with path.open("rb") as handle:
        raw = handle.read(MAX_BYTES + 1)
    if len(raw) > MAX_BYTES:
        raise ValueError(f"{path.name}: input exceeds byte limit.")
    return raw


def import_decoil_files(bed_path, summary_path=None):
    """Read only explicitly named files, with a bounded read per file."""
    bed = Path(bed_path).expanduser()
    summary = Path(summary_path).expanduser() if summary_path is not None else None
    return import_decoil(_read_bounded(bed), bed_name=bed.name,
        summary_raw=_read_bounded(summary) if summary is not None else None,
        summary_name=summary.name if summary is not None else "summary.txt")
