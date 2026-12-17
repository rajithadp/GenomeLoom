"""AA graph-to-path checks using reported coordinates and edge existence.

This module implements the archive-audited structural criteria, without
asserting copy-number flow, read evidence, complete reconstruction, or
physical ecDNA localization. It does not infer a reference assembly.
"""
from __future__ import annotations

from collections import defaultdict

def vkey(token):
    chrom, rest = token.rsplit(":", 1)
    return chrom, int(rest[:-1]), rest[-1]


def vertex(chrom, pos, side):
    return chrom, pos, side


def token(v):
    return f"{v[0]}:{v[1]}{v[2]}"


def pair(a, b):
    # Breakpoint graph edges connect oriented vertices; record ordering
    # does not impose a path traversal direction. Preserve endpoint sides.
    return tuple(sorted((a, b)))


def ends(fragment):
    s = fragment.segment
    a, b = vertex(s.chrom, s.start, "-"), vertex(s.chrom, s.end, "+")
    if fragment.orientation == "+":
        return a, b
    if fragment.orientation == "-":
        return b, a
    raise ValueError("Invalid fragment orientation")


class GraphIndex:
    def __init__(self, graph):
        self._tile_cache = {}
        self.by_start = defaultdict(list)
        self.vertices = set()
        self.junctions = defaultdict(list)
        self.sources = defaultdict(list)
        for e in graph.sequence_edges:
            a, b = vkey(e.start.token), vkey(e.end.token)
            self.vertices.update((a, b))
            self.by_start[(a[0], a[1])].append(e)
        for e in graph.breakpoint_edges:
            a, b = vkey(e.start.token), vkey(e.end.token)
            if e.kind == "source":
                if e.start.external != e.end.external:
                    self.sources[b if e.start.external else a].append(e)
            elif not e.start.external and not e.end.external:
                self.junctions[pair(a, b)].append(e)

    def tile(self, chrom, start, end):
        key = (chrom, start, end)
        if key not in self._tile_cache:
            self._tile_cache[key] = self._find_tiling(chrom, start, end)
        return self._tile_cache[key]

    def _find_tiling(self, chrom, start, end):
        """Map an interval to a unique exact contiguous sequence-edge tiling.

        This deliberately does not choose among ambiguous overlapping graph
        edges, convert coordinates, or clip the reported fragment. The AA
        graph size field is not used as a coordinate convention.
        """
        left, right = vertex(chrom, start, "-"), vertex(chrom, end, "+")
        if left not in self.vertices or right not in self.vertices:
            return "Missing_boundary", ()
        current = start
        tiled = []
        while current <= end:
            # One matching start may have multiple reported sequence edges;
            # only candidates contained in the fragment are considered.
            candidates = [e for e in self.by_start[(chrom, current)]
                          if e.end.position <= end and e.end.position >= current]
            if not candidates:
                return "Gap_or_overhang", ()
            if len(candidates) != 1:
                return "Ambiguous_tiling", ()
            e = candidates[0]
            tiled.append(e)
            current = e.end.position + 1
        if current != end + 1:
            return "Gap_or_overhang", ()
        return ("Exact" if len(tiled) == 1 else "Tiled"), tuple(tiled)

    def junction(self, a, b):
        matches = self.junctions.get(pair(a,b), ())
        if matches:
            return "Present", matches
        if a not in self.vertices or b not in self.vertices:
            return "Endpoint_missing", ()
        return "Junction_missing", ()

    def source(self, a):
        matches = self.sources.get(a, ())
        if matches:
            return "Present", matches
        return ("Source_missing" if a in self.vertices else "Endpoint_missing"), ()


def audit_path(index, filename, path):
    if not path.fragments:
        raise ValueError("A reported path must contain at least one fragment.")
    fragments, junctions = [], []
    path_key = dict(file=filename, path_id=path.id)

    def add_check(check_type, order, a, b=None):
        state, matches = index.source(a) if b is None else index.junction(a,b)
        junctions.append(dict(**path_key, check_type=check_type, order=order,
                              vertex_a=token(a), vertex_b="External/unknown" if b is None else token(b),
                              status=state, n_matching_edges=len(matches),
                              candidate_edge_types=";".join(e.kind for e in matches),
                              candidate_graph_lines=";".join(str(e.line_no) for e in matches),
                              candidate_copy_counts=";".join(e.raw_fields[2] for e in matches),
                              candidate_read_pair_values=";".join(e.raw_fields[3] for e in matches)))

    for order, fragment in enumerate(path.fragments, 1):
        segment = fragment.segment
        status, tiles = index.tile(segment.chrom, segment.start, segment.end)
        fragments.append(dict(**path_key, fragment_order=order, segment_id=segment.id,
                              chrom=segment.chrom, start=segment.start, end=segment.end,
                              orientation=fragment.orientation, mapping_status=status,
                              n_sequence_edges=len(tiles),
                              graph_sequence_lines=";".join(str(e.line_no) for e in (
                                  tiles if fragment.orientation == "+" else reversed(tiles)))))
        # For a merged reference fragment, check every internal adjacency.
        # Edges are undirected between oriented vertices, so sorting the pair
        # makes forward/reverse checks equivalent.
        for left, right in zip(tiles, tiles[1:]):
            add_check("Within_tiled_fragment", order, vkey(left.end.token), vkey(right.start.token))

    boundaries = [ends(f) for f in path.fragments]
    for order in range(len(boundaries) - 1):
        add_check("Between_fragments", order+1, boundaries[order][1], boundaries[order+1][0])
    if path.circular:
        add_check("Circular_closure", len(boundaries), boundaries[-1][1], boundaries[0][0])
    else:
        add_check("Linear_start_source", 1, boundaries[0][0])
        add_check("Linear_end_source", len(boundaries), boundaries[-1][1])

    mapping_ok = all(r["mapping_status"] in {"Exact","Tiled"} for r in fragments)
    joins_ok = all(r["status"] == "Present" for r in junctions)
    summary = dict(**path_key, topology=path.topology, path_copy_count=path.copy_count,
                   length_bp=path.length_bp, n_fragments=len(fragments),
                   exact_fragments=sum(r["mapping_status"]=="Exact" for r in fragments),
                   tiled_fragments=sum(r["mapping_status"]=="Tiled" for r in fragments),
                   unmapped_fragments=sum(r["mapping_status"] not in {"Exact","Tiled"} for r in fragments),
                   n_junction_checks=len(junctions),
                   present_junctions=sum(r["status"]=="Present" for r in junctions),
                   missing_junctions=sum(r["status"]!="Present" for r in junctions),
                   ambiguous_edge_matches=sum(r["n_matching_edges"]>1 for r in junctions),
                   sequence_mapping_pass=mapping_ok, junction_existence_pass=joins_ok,
                   graph_consistent=mapping_ok and joins_ok)
    return summary, fragments, junctions
