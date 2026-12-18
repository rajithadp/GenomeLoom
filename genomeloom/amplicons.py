"""Import reconstructed CoRAL/AmpliconArchitect paths.

This module describes a caller's reported structures, not de novo ecDNA
detection. Coordinates are preserved verbatim from the source file; the
documented first-base / last-base inclusive lengths are used for plotting.
No coordinate conversion or reference build inference is performed.
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass


@dataclass(frozen=True)
class Segment:
    id: int
    chrom: str
    start: int
    end: int

    @property
    def length_bp(self) -> int:
        return self.end - self.start + 1


@dataclass(frozen=True)
class Fragment:
    segment: Segment
    orientation: str


@dataclass(frozen=True)
class ReconstructedPath:
    id: int
    copy_count: float
    fragments: tuple[Fragment, ...]
    circular: bool
    metadata: tuple[tuple[str, str], ...]
    source_tokens: tuple[str, ...] = ()
    linear_path_rotated: bool = False
    source_record_type: str = "Cycle"

    @property
    def topology(self) -> str:
        return "Reported cyclic path" if self.circular else "Reported linear path"

    @property
    def length_bp(self) -> int:
        # Count all occurrences, including repeated segments.
        return sum(f.segment.length_bp for f in self.fragments)


@dataclass(frozen=True)
class Reconstruction:
    segments: tuple[Segment, ...]
    paths: tuple[ReconstructedPath, ...]
    source: str
    assembly: str
    path_constraints: tuple[str, ...]
    intervals: tuple[Segment, ...] = ()


def parse_cycles(text: str, *, source: str = "Unspecified",
                 assembly: str = "Unspecified") -> Reconstruction:
    """Parse documented CoRAL / AA cycles text.

    CoRAL may emit explicit Path= records for linear traversals and Cycle=
    records for cyclic traversals. Both share the same unique path ID inventory;
    retain their original record label. Explicit Path= records must contain valid
    linear source/sink markers. Source/sink markers 0+ and 0- are not sequence.
    Legacy AA Cycle= files may
    represent the same linear path with a rotated token list: the 0-
    must immediately precede 0+ in cyclic order. Normalize at 0+ without
    reversing fragments, and retain the original token order. Other zero
    patterns are rejected. Recognizable interval-only files, with or
    without the segment-list header, report no paths; this is not
    evidence that ecDNA is absent or that reconstruction completed. Optional caller
    metadata is retained but not independently validated.
    """
    segments: dict[int, Segment] = {}
    records: list[tuple[int, str, dict[str, str]]] = []
    constraints: list[str] = []
    intervals: dict[int, Segment] = {}
    for line_no, raw in enumerate(text.splitlines(), 1):
        line = raw.strip()
        if not line or line.startswith("#") or line.startswith("List of "):
            continue
        if line.startswith("Path constraint"):
            constraints.append(line)
            continue
        if line.startswith(("Segment\t", "Segment ", "Interval\t", "Interval ")):
            parts = line.split()
            if len(parts) != 5:
                raise ValueError(f"Line {line_no}: expected five interval/segment fields.")
            tag, raw_id, chrom, raw_start, raw_end = parts
            try:
                ident, start, end = int(raw_id), int(raw_start), int(raw_end)
            except ValueError as exc:
                raise ValueError(f"Line {line_no}: invalid interval/segment integer.") from exc
            if ident <= 0 or start < 0 or end < start:
                raise ValueError(f"Line {line_no}: invalid interval/segment coordinates or ID.")
            if tag == "Segment":
                if ident in segments:
                    raise ValueError(f"Line {line_no}: duplicate segment ID {ident}.")
                segments[ident] = Segment(ident, chrom, start, end)
            else:
                if ident in intervals:
                    raise ValueError(f"Line {line_no}: duplicate interval ID {ident}.")
                intervals[ident] = Segment(ident, chrom, start, end)
            continue
        if line.startswith(("Cycle=", "Path=")):
            record_type = line.partition("=")[0]
            fields: dict[str, str] = {}
            for entry in line.split(";"):
                if not entry.strip():
                    continue
                key, sep, value = entry.partition("=")
                key = key.strip()
                if not sep or not key or key in fields:
                    raise ValueError(f"Line {line_no}: malformed or duplicate cycle field.")
                fields[key] = value.strip()
            other_type = "Path" if record_type == "Cycle" else "Cycle"
            if other_type in fields:
                raise ValueError(f"Line {line_no}: conflicting Cycle and Path identifier fields.")
            records.append((line_no, record_type, fields))
            continue
        raise ValueError(f"Line {line_no}: unsupported cycles-file record.")

    if not segments and not records and intervals and not constraints:
        return Reconstruction((), (), source, assembly, (), tuple(intervals.values()))
    if not segments or not records:
        raise ValueError("Cycles file must contain segment definitions and at least one path.")

    paths: list[ReconstructedPath] = []
    seen: set[int] = set()
    for line_no, record_type, fields in records:
        try:
            path_id = int(fields[record_type])
            copy_count = float(fields["Copy_count"])
            items = fields["Segments"].split(",")
        except (KeyError, ValueError) as exc:
            raise ValueError(f"Line {line_no}: missing/invalid {record_type}, Copy_count or Segments.") from exc
        if path_id <= 0 or path_id in seen:
            raise ValueError(f"Line {line_no}: invalid/duplicate path ID {path_id}.")
        if not math.isfinite(copy_count) or copy_count < 0:
            raise ValueError(f"Line {line_no}: invalid path copy count.")
        source_tokens = tuple(item.strip() for item in items)
        uses = []
        for item in source_tokens:
            match = re.fullmatch(r"(\d+)([+-])", item.strip())
            if not match:
                raise ValueError(f"Line {line_no}: invalid oriented segment {item!r}.")
            uses.append((int(match[1]), match[2]))
        circular = not any(ident == 0 for ident, _ in uses)
        rotated = False
        if record_type == "Path" and circular:
            raise ValueError(f"Line {line_no}: explicit Path requires linear source/sink markers.")
        if not circular:
            if len(uses) < 3 or uses.count((0, "+")) != 1 or uses.count((0, "-")) != 1:
                raise ValueError(f"Line {line_no}: invalid linear source/sink markers.")
            source_index = uses.index((0, "+"))
            sink_index = uses.index((0, "-"))
            if (sink_index + 1) % len(uses) != source_index:
                raise ValueError(f"Line {line_no}: linear source/sink markers must be cyclically adjacent.")
            rotated = source_index != 0
            ordered = uses[source_index:] + uses[:source_index]
            uses = ordered[1:-1]
        fragments = []
        for ident, strand in uses:
            if ident not in segments:
                raise ValueError(f"Line {line_no}: undefined segment {ident}.")
            fragments.append(Fragment(segments[ident], strand))
        if not fragments:
            raise ValueError(f"Line {line_no}: path contains no sequence fragments.")
        metadata = tuple((k, v) for k, v in fields.items()
                         if k not in {record_type, "Copy_count", "Segments"})
        paths.append(ReconstructedPath(path_id, copy_count, tuple(fragments), circular, metadata,
                                       source_tokens, rotated, record_type))
        seen.add(path_id)
    return Reconstruction(tuple(segments.values()), tuple(paths), source, assembly,
                          tuple(constraints), tuple(intervals.values()))


def fragment_rows(path: ReconstructedPath) -> list[dict]:
    """Ordered, source-coordinate records; repeated fragments are kept."""
    return [
        {"path_id": path.id, "topology": path.topology, "path_copy_count": path.copy_count,
         "order": i, "segment_id": f.segment.id, "chrom": f.segment.chrom,
         "source_start": f.segment.start, "source_end": f.segment.end,
         "orientation": f.orientation, "length_bp": f.segment.length_bp}
        for i, f in enumerate(path.fragments, 1)
    ]


# Deliberately invented data, not a reconstruction of a patient/cell line.
DEMO_CYCLES = """# Synthetic demonstration; no biological inference
Interval\t1\tchr11\t1000000\t1289999
Interval\t2\tchr8\t2000000\t2159999
List of cycle segments
Segment\t1\tchr11\t1000000\t1119999
Segment\t2\tchr11\t1200000\t1289999
Segment\t3\tchr8\t2000000\t2159999
List of longest subpath constraints
Path constraint\t1\t1+,2-\tSupport<=6\tSatisfied
Cycle=1;Copy_count=18.5;Segments=1+,2-,3+,2-;Path_constraints_satisfied=1
Cycle=2;Copy_count=3;Segments=0+,1+,3-,0-;Path_constraints_satisfied=
"""
