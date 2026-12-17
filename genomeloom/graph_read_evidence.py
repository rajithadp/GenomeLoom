"""Explicit graph-to-BAM junction transfer, without inferring coordinate origin.

Only reported discordant internal edges with distinct oriented vertices are
eligible for direct SA-link inspection. An edge remains a caller hypothesis;
parallel edges sharing endpoints cannot be distinguished by this scanner.
"""
from __future__ import annotations

from dataclasses import dataclass
from hashlib import sha256
from typing import Iterable

from genomeloom.breakpoint_graph import BreakpointEdge, GraphEdge
from genomeloom.junction_evidence import Endpoint

ORIGINS = ("0-based inclusive", "1-based inclusive")


def graph_text_sha256(text: str) -> str:
    """Hash the exact decoded text supplied to the parser, encoded as UTF-8."""
    return sha256(text.encode("utf-8")).hexdigest()


def inspectable(edge: GraphEdge) -> bool:
    return (
        isinstance(edge, BreakpointEdge)
        and edge.kind == "discordant"
        and not edge.start.external
        and not edge.end.external
        and (edge.start.chrom, edge.start.position, edge.start.side)
        != (edge.end.chrom, edge.end.position, edge.end.side)
    )


def graph_edge_endpoints(edge: GraphEdge, origin: str) -> tuple[Endpoint, Endpoint]:
    """Convert caller coordinates to the scanner's included, 1-based bases."""
    if origin not in ORIGINS:
        raise ValueError("Declare the graph coordinate origin explicitly.")
    if not inspectable(edge):
        raise ValueError("Only discordant internal edges with distinct oriented endpoints are supported.")
    shift = 1 if origin == ORIGINS[0] else 0
    return tuple(
        Endpoint(v.chrom, v.position + shift, "L" if v.side == "-" else "R")
        for v in (edge.start, edge.end)
    )


@dataclass(frozen=True)
class JunctionChoice:
    edge: BreakpointEdge
    # Path occurrence information is separate from the graph record order.
    path_id: int | None = None
    check_type: str | None = None
    order: int | None = None
    path_vertex_a: str | None = None
    path_vertex_b: str | None = None
    n_matching_edges: int | None = None

    @property
    def label(self) -> str:
        prefix = (f"{self.check_type}, occurrence {self.order} · "
                  if self.path_id is not None else "")
        return (f"{prefix}line {self.edge.line_no} · "
                f"{self.edge.start.token} ↔ {self.edge.end.token}")


def graph_choices(edges: Iterable[GraphEdge]) -> tuple[JunctionChoice, ...]:
    return tuple(JunctionChoice(e) for e in edges if inspectable(e))


def path_choices(edges: Iterable[GraphEdge], checks: Iterable[dict]) -> tuple[JunctionChoice, ...]:
    """Retain each matched occurrence and each selectable reported graph line.

    The supplied checks must come from the selected path's structural audit.
    Verify the vertices as well as line number; never choose a unique edge
    when there are parallel candidates.
    """
    by_line = {e.line_no: e for e in edges if inspectable(e)}
    choices = []
    for row in checks:
        if row["status"] != "Present":
            continue
        def key(token):
            chrom, rest = token.rsplit(":", 1)
            return chrom, int(rest[:-1]), rest[-1]
        if row["vertex_b"] == "External/unknown":
            continue
        expected = sorted((key(row["vertex_a"]), key(row["vertex_b"])))
        for line in row["candidate_graph_lines"].split(";"):
            if not line:
                continue
            e = by_line.get(int(line))
            if e is None:
                continue
            observed = sorted((key(e.start.token), key(e.end.token)))
            if observed != expected:
                raise ValueError("Path audit candidate line does not match the reported graph vertices.")
            choices.append(JunctionChoice(e, row["path_id"], row["check_type"],
                                           row["order"], row["vertex_a"], row["vertex_b"],
                                           row["n_matching_edges"]))
    return tuple(choices)


def junction_provenance(choice: JunctionChoice, origin: str, *,
                        graph_file: str, graph_digest: str, assembly: str,
                        cycles_file: str | None = None,
                        cycles_digest: str | None = None,
                        path_graph_consistent: bool | None = None) -> dict:
    a, b = graph_edge_endpoints(choice.edge, origin)
    e = choice.edge
    return dict(graph_file=graph_file, graph_text_sha256=graph_digest,
                graph_assembly=assembly, graph_coordinate_origin=origin,
                graph_line=e.line_no, graph_edge_type=e.kind,
                graph_vertex_a=e.start.token, graph_vertex_b=e.end.token,
                graph_raw_record="\t".join(e.raw_fields),
                graph_reported_copy_count=e.copy_count,
                graph_reported_read_pair_value=e.reported_read_pairs,
                graph_homology_size=e.homology_size,
                graph_homology_sequence=e.homology_sequence,
                endpoint_a_chrom=a.chrom, endpoint_a_pos1=a.pos1, endpoint_a_side=a.side,
                endpoint_b_chrom=b.chrom, endpoint_b_pos1=b.pos1, endpoint_b_side=b.side,
                cycles_file=cycles_file, cycles_text_sha256=cycles_digest,
                path_id=choice.path_id, path_check_type=choice.check_type,
                path_occurrence=choice.order, path_vertex_a=choice.path_vertex_a,
                path_vertex_b=choice.path_vertex_b,
                path_matching_graph_edges=choice.n_matching_edges,
                path_graph_consistent=path_graph_consistent)
