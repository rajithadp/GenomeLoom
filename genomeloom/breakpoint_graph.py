"""Loss-preserving import of AmpliconArchitect breakpoint graph text.

Coordinates and reported numbers retain their caller meaning. No SV calling,
copy-number inference, reference conversion, or ecDNA classification is done.
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass

EDGE_TYPES = ("sequence", "concordant", "discordant", "source")
_VERTEX = re.compile(r"([^\s]+):(-?\d+)([+-])")


@dataclass(frozen=True)
class Vertex:
    chrom: str
    position: int
    side: str
    token: str

    @property
    def external(self) -> bool:
        return self.position == -1


@dataclass(frozen=True)
class SequenceEdge:
    line_no: int
    start: Vertex
    end: Vertex
    copy_count: float
    average_coverage: float
    reported_size: int
    mapped_reads: int
    raw_fields: tuple[str, ...]

    kind = "sequence"

    @property
    def inclusive_span(self) -> int:
        return self.end.position - self.start.position + 1


@dataclass(frozen=True)
class BreakpointEdge:
    line_no: int
    kind: str
    start: Vertex
    end: Vertex
    copy_count: float
    reported_read_pairs: float
    homology_size: int | None
    homology_sequence: str | None
    raw_fields: tuple[str, ...]


GraphEdge = SequenceEdge | BreakpointEdge


@dataclass(frozen=True)
class BreakpointGraph:
    edges: tuple[GraphEdge, ...]
    headers: tuple[str, ...]
    assembly: str

    @property
    def sequence_edges(self) -> tuple[SequenceEdge, ...]:
        return tuple(e for e in self.edges if isinstance(e, SequenceEdge))

    @property
    def breakpoint_edges(self) -> tuple[BreakpointEdge, ...]:
        return tuple(e for e in self.edges if isinstance(e, BreakpointEdge))


def _vertex(token: str) -> Vertex:
    match = _VERTEX.fullmatch(token)
    if not match:
        raise ValueError(f"invalid vertex {token!r}")
    chrom, pos, side = match.groups()
    if int(pos) < -1:
        raise ValueError(f"invalid vertex position {pos}")
    return Vertex(chrom, int(pos), side, token)


def _number(token: str) -> float:
    x = float(token)
    if not math.isfinite(x):
        raise ValueError(f"non-finite numeric field {token!r}")
    return x


def _integer(token: str) -> int:
    return int(token)


def parse_graph(text: str, *, assembly: str = "Unspecified") -> BreakpointGraph:
    """Parse documented AA graph columns, preserving empty final fields.

    Vertex identities use the reported chromosome, position, and side. -1 is
    an external/unknown sentinel, not a genomic coordinate. Reported size is
    kept separately from inclusive coordinate span. Repeated and self edges
    are retained, and numeric metadata is imported without reinterpretation.
    """
    edges: list[GraphEdge] = []
    headers: list[str] = []
    section = None
    for line_no, raw in enumerate(text.splitlines(), 1):
        if not raw.strip() or raw.lstrip().startswith("#"):
            continue
        if raw.startswith("SequenceEdge:"):
            if section is not None:
                raise ValueError(f"Line {line_no}: unexpected sequence header.")
            section = "sequence"
            headers.append(raw)
            continue
        if raw.startswith("BreakpointEdge:"):
            if section != "sequence":
                raise ValueError(f"Line {line_no}: unexpected breakpoint header.")
            section = "breakpoint"
            headers.append(raw)
            continue

        # Do not strip the whole line: an empty last homology field is real.
        fields = tuple(raw.split("\t"))
        kind = fields[0]
        try:
            if kind == "sequence":
                if section != "sequence" or len(fields) != 7:
                    raise ValueError("expected seven sequence fields in sequence section")
                start, end = _vertex(fields[1]), _vertex(fields[2])
                if (start.external or end.external or start.chrom != end.chrom
                        or start.position > end.position
                        or (start.side, end.side) != ("-", "+")):
                    raise ValueError("invalid sequence endpoints")
                edges.append(SequenceEdge(
                    line_no, start, end, _number(fields[3]), _number(fields[4]),
                    _integer(fields[5]), _integer(fields[6]), fields))
            elif kind in EDGE_TYPES[1:]:
                if section != "breakpoint" or len(fields) != 6:
                    raise ValueError("expected six breakpoint fields in breakpoint section")
                endpoints = fields[1].split("->")
                if len(endpoints) != 2:
                    raise ValueError("invalid breakpoint endpoint pair")
                start, end = map(_vertex, endpoints)
                # The two sentinels are not merged; retain the exact source token.
                # Endpoint/category inconsistencies can be audited separately.
                hsize = None if fields[4] == "None" else _integer(fields[4])
                hseq = None if fields[5] == "None" else fields[5]
                edges.append(BreakpointEdge(
                    line_no, kind, start, end, _number(fields[2]),
                    _number(fields[3]), hsize, hseq, fields))
            else:
                raise ValueError(f"unsupported graph record {kind!r}")
        except ValueError as exc:
            raise ValueError(f"Line {line_no}: {exc}.") from exc
    if len(headers) != 2:
        raise ValueError("Graph file must contain both section headers.")
    return BreakpointGraph(tuple(edges), tuple(headers), assembly)


def edge_rows(graph: BreakpointGraph) -> list[dict]:
    """One row per reported edge, in original order; no aggregation."""
    rows = []
    for edge in graph.edges:
        row = dict(line_no=edge.line_no, edge_type=edge.kind,
                   start_vertex=edge.start.token, end_vertex=edge.end.token,
                   start_chrom=edge.start.chrom, start_pos=edge.start.position,
                   start_side=edge.start.side, start_external=edge.start.external,
                   end_chrom=edge.end.chrom, end_pos=edge.end.position,
                   end_side=edge.end.side, end_external=edge.end.external,
                   copy_count=edge.copy_count,
                   raw_record="\t".join(edge.raw_fields))
        if isinstance(edge, SequenceEdge):
            row.update(average_coverage=edge.average_coverage,
                       reported_size=edge.reported_size,
                       inclusive_span=edge.inclusive_span,
                       mapped_reads=edge.mapped_reads)
        else:
            row.update(reported_read_pairs=edge.reported_read_pairs,
                       homology_size=edge.homology_size,
                       homology_sequence=edge.homology_sequence,
                       homology_size_raw=edge.raw_fields[4],
                       homology_sequence_raw=edge.raw_fields[5])
        rows.append(row)
    return rows


# Synthetic graph, not reconstructed from a biological sample.
DEMO_GRAPH = """SequenceEdge: StartPosition, EndPosition, PredictedCopyCount, AverageCoverage, Size, NumberReadsMapped
sequence\tchr11:1000000-\tchr11:1119999+\t8\t32\t119999\t12000
sequence\tchr11:1120000-\tchr11:1209999+\t6\t24\t89999\t8000
sequence\tchr8:2000000-\tchr8:2159999+\t12\t48\t159999\t16000
BreakpointEdge: StartPosition->EndPosition, PredictedCopyCount, NumberOfReadPairs, HomologySizeIfAvailable(<0ForInsertions), Homology/InsertionSequence
concordant\tchr11:1119999+->chr11:1120000-\t4\t0\tNone\tNone
discordant\tchr11:1209999+->chr8:2000000-\t6\t18\t0\t
discordant\tchr8:2159999+->chr11:1000000-\t6\t20\t3\tATG
source\tchr11:-1-->chr11:1000000-\t2\t0.0001\tNone\tNone
"""
