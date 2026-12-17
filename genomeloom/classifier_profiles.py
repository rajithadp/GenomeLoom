"""Loss-preserving import of AmpliconClassifier amplicon-level profiles.

No path-level assignment or new classification is performed. The source schema
is documented in https://github.com/AmpliconSuite/AmpliconClassifier#3-outputs .
"""
from __future__ import annotations

import csv
from hashlib import sha256
import io
from pathlib import Path

REQUIRED_COLUMNS = (
    "sample_name", "amplicon_number", "amplicon_decomposition_class", "ecDNA+", "BFB+",
)
OPTIONAL_FLAGS = ("FAN+",)
FLAG_VALUES = {"Positive", "None detected"}
SCOPE = (
    "External AmpliconClassifier prediction for the entire declared AA amplicon, "
    "not for a selected path. GenomeLoom neither runs the classifier nor verifies "
    "its accuracy or physical ecDNA localization. Pairing is user-attested, not "
    "established by a sample name, amplicon number or input checksum alone. "
    "None detected, missing values and unavailable matches do not establish ecDNA absence."
)


def parse_profiles(text):
    """Read tabular values as strings, including unknown and optional fields.

    Reject malformed tables instead of shifting columns or guessing aliases.
    Keep the ending physical source line of each logical TSV record (ordinary
    classifier output has one record per line). Empty physical lines are ignored.
    """
    reader = csv.reader(io.StringIO(text.removeprefix("\ufeff"), newline=""),
                        delimiter="\t", strict=True)
    try:
        header = next((row for row in reader if row), None)
        if header is None:
            raise ValueError("Classification profile is empty.")
        if any(not c.strip() for c in header) or len(set(header)) != len(header):
            raise ValueError("Classification profile has blank or duplicate column names.")
        missing = [c for c in REQUIRED_COLUMNS if c not in header]
        if missing:
            raise ValueError("Missing required classification columns: " + ", ".join(missing))
        rows = []
        for cells in reader:
            if not cells:
                continue
            if len(cells) != len(header):
                raise ValueError(f"Classification profile line {reader.line_num} has the wrong number of fields.")
            record = dict(zip(header, cells))
            if not record["sample_name"].strip() or not record["amplicon_number"].strip():
                raise ValueError(f"Classification profile line {reader.line_num} has a missing match key.")
            rows.append((reader.line_num, record))
    except csv.Error as exc:
        raise ValueError(f"Malformed classification TSV near line {reader.line_num}: {exc}") from exc
    return header, rows


def match_profile_file(filename, *, sample, amplicon_number, assembly,
                       classifier_version=None):
    """Match one exact key, never infer from filenames or select a duplicate.

    The caller must enforce user attestation and reference assembly compatibility.
    Only the matching row is exported; unrelated cohort records are not included.
    """
    path = Path(filename).expanduser()
    result = dict(status="Not_assessed", scope=SCOPE, file=path.name,
                  raw_file_sha256=None, bytes=None, declared_sample=sample,
                  declared_amplicon_number=amplicon_number,
                  declared_assembly=assembly, declared_classifier_version=classifier_version,
                  n_records=None, n_matches=None, source_line=None, columns=[],
                  reported_row=None, warnings=[], error=None)
    try:
        raw = path.read_bytes()
        result.update(raw_file_sha256=sha256(raw).hexdigest(), bytes=len(raw))
        header, rows = parse_profiles(raw.decode("utf-8-sig"))
    except (OSError, UnicodeError, ValueError) as exc:
        result["error"] = str(exc)
        return result
    matches = [(line, row) for line, row in rows
               if row["sample_name"] == sample and row["amplicon_number"] == amplicon_number]
    result.update(columns=header, n_records=len(rows), n_matches=len(matches))
    if not matches:
        result.update(status="No_matching_record", error="No exact sample/amplicon key found.")
        return result
    if len(matches) != 1:
        result.update(status="Ambiguous_match", error="Multiple records have the exact sample/amplicon key; no row selected.")
        return result
    line, row = matches[0]
    result.update(status="Matched", source_line=line, reported_row=row)
    if not row["amplicon_decomposition_class"].strip():
        result["warnings"].append("Decomposition class is blank; no class inferred.")
    for flag in ("ecDNA+", "BFB+", *OPTIONAL_FLAGS):
        if flag not in row:
            result["warnings"].append(f"{flag} is not present in this profile schema.")
        elif row[flag] not in FLAG_VALUES:
            result["warnings"].append(f"{flag} is missing or nonstandard; source value retained without interpretation.")
    return result
