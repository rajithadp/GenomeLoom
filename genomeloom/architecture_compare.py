"""Exact coordinate-based comparison of externally reported amplicon paths.

This module does not reconstruct, classify, or select a biologically correct
path. It deliberately ignores caller segment IDs, copy-count scaling and the
arbitrary start/direction of an otherwise equivalent sequence traversal.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
import hashlib
import json

from genomeloom.amplicons import ReconstructedPath, parse_cycles
from genomeloom.path_annotations import ORIGINS, fragment_positions

SCOPE = (
    "Comparison of caller-reported reference traversals only. Neither exact "
    "agreement nor overlap establishes physical ecDNA, full molecule phasing, "
    "sequence identity, reconstruction accuracy, or a preferred caller."
)
ASSEMBLIES = ("GRCh37", "GRCh38", "Synthetic")
MAX_FRAGMENTS = 50000


@dataclass(frozen=True, order=True)
class Span:
    chrom: str
    start0: int
    end0: int
    orientation: str

    @property
    def length(self):
        return self.end0 - self.start0

    def reversed(self):
        return Span(self.chrom, self.start0, self.end0, "-" if self.orientation == "+" else "+")

    @property
    def entry(self):
        # A reference boundary and the retained interval side, not a read alignment
        # strand. At lower boundary sequence lies right; at upper it lies left.
        return (self.chrom, self.start0, "R") if self.orientation == "+" else (self.chrom, self.end0, "L")

    @property
    def exit(self):
        return (self.chrom, self.end0, "L") if self.orientation == "+" else (self.chrom, self.start0, "R")


def _contiguous(a, b):
    return (a.chrom == b.chrom and a.orientation == b.orientation and
            (a.end0 == b.start0 if a.orientation == "+" else b.end0 == a.start0))


def _merge(a, b):
    return Span(a.chrom, min(a.start0,b.start0), max(a.end0,b.end0), a.orientation)


def normalize_path(path: ReconstructedPath, origin: str) -> tuple[Span, ...]:
    """Merge only directly consecutive collinear half-open spans.

    A cyclic path may start inside a merged block; handle that boundary too.
    Repeats, overlaps, gaps, orientation changes and chromosome changes stay
    explicit. No heuristic breakpoint tolerance is applied.
    """
    if not path.fragments or len(path.fragments) > MAX_FRAGMENTS:
        raise ValueError(f"Comparison requires 1–{MAX_FRAGMENTS:,} fragment occurrences per path.")
    spans = tuple(Span(r["chrom"], r["reference_start0"], r["reference_end0"], r["orientation"])
                  for r in fragment_positions(path, origin))
    return normalize_spans(spans, path.circular, expected_length=path.length_bp)


def normalize_spans(spans, circular, *, expected_length):
    """Caller-independent collinear merge of already normalized oriented spans."""
    if not spans or len(spans) > MAX_FRAGMENTS:
        raise ValueError(f"Comparison requires 1–{MAX_FRAGMENTS:,} fragment occurrences per path.")
    out = []
    for x in spans:
        if x.start0 < 0 or x.end0 <= x.start0 or x.orientation not in ("+", "-"):
            raise ValueError("Invalid normalized oriented span.")
        if out and _contiguous(out[-1], x):
            out[-1] = _merge(out[-1], x)
        else:
            out.append(x)
    if circular and len(out) > 1 and _contiguous(out[-1], out[0]):
        out[0] = _merge(out.pop(), out[0])
    if sum(s.length for s in out) != expected_length:
        raise ValueError("Normalization changed reported traversal length.")
    return tuple(out)


def least_rotation(items):
    """Lexicographically least cyclic rotation in linear time (Booth's algorithm)."""
    n = len(items)
    if n < 2:
        return items
    i,j,k = 0,1,0
    while i < n and j < n and k < n:
        x,y = items[(i+k)%n],items[(j+k)%n]
        if x == y:
            k += 1
        elif x > y:
            i += k+1
            if i == j:
                i += 1
            k = 0
        else:
            j += k+1
            if i == j:
                j += 1
            k = 0
    start = min(i,j)
    return items[start:] + items[:start]


def canonical_path(spans, circular):
    rev = tuple(s.reversed() for s in reversed(spans))
    if circular:
        return min(least_rotation(spans), least_rotation(rev))
    return min(spans,rev)


def breakpoint_occurrences(spans, circular):
    """Unordered pairs of retained reference boundary sides after collinear merging.

    A reversed traversal exchanges entry and exit but does not change boundary
    sides. Repeated adjacencies count repeatedly, closure once. Linear
    source/sink boundaries are not internal junctions.
    """
    adjacent = zip(spans, spans[1:] + (spans[:1] if circular else ()))
    return Counter(tuple(sorted((a.exit,b.entry))) for a,b in adjacent)


def _span_row(x):
    return dict(chrom=x.chrom,start0=x.start0,end0=x.end0,orientation=x.orientation,length_bp=x.length)


def _coverage(spans_a,spans_b):
    """Exact common reference partition and per-position traversal multiplicity."""
    events = defaultdict(lambda: defaultdict(lambda: [0,0]))
    for side,spans in enumerate((spans_a,spans_b)):
        for s in spans:
            events[s.chrom][s.start0][side] += 1
            events[s.chrom][s.end0][side] -= 1
    rows = []
    unique_a = unique_b = common = occ_a = occ_b = common_occ = 0
    for chrom,ev in sorted(events.items()):
        a=b=0
        prev=None
        for pos,(da,db) in sorted(ev.items()):
            if prev is not None and (a or b):
                size=pos-prev
                unique_a += size if a else 0
                unique_b += size if b else 0
                common += size if a and b else 0
                occ_a += size*a
                occ_b += size*b
                common_occ += size*min(a,b)
                row=dict(chrom=chrom,start0=prev,end0=pos,length_bp=size,A_occurrences=a,B_occurrences=b)
                if (rows and rows[-1]["chrom"]==chrom and rows[-1]["end0"]==prev and
                        rows[-1]["A_occurrences"]==a and rows[-1]["B_occurrences"]==b):
                    rows[-1]["end0"]=pos
                    rows[-1]["length_bp"]+=size
                else:
                    rows.append(row)
            a+=da
            b+=db
            if a<0 or b<0:
                raise ValueError("Invalid reference multiplicity accounting.")
            prev=pos
        if a or b:
            raise ValueError("Unbalanced reference multiplicity events.")
    return rows, dict(A_unique_reference_bp=unique_a,B_unique_reference_bp=unique_b,
                      shared_unique_reference_bp=common,A_only_reference_bp=unique_a-common,
                      B_only_reference_bp=unique_b-common,A_traversal_bp=occ_a,B_traversal_bp=occ_b,
                      shared_multiplicity_bp=common_occ,A_excess_multiplicity_bp=occ_a-common_occ,
                      B_excess_multiplicity_bp=occ_b-common_occ,
                      unique_reference_jaccard=common/(unique_a+unique_b-common),
                      multiplicity_jaccard=common_occ/(occ_a+occ_b-common_occ))


def compare_normalized_geometry(a,b,*,circular_a,circular_b,length_a,length_b):
    """Compare normalized oriented spans from any supported native format.

    Reuse exact reference multiplicity and canonical traversal semantics.
    Inputs must already be in 0-based half-open coordinates and collinearly
    normalized by the caller-independent geometry adapter.
    """
    a,b=tuple(a),tuple(b)
    if not a or not b:
        raise ValueError("Both reported paths require normalized spans.")
    canon_a,canon_b=canonical_path(a,circular_a),canonical_path(b,circular_b)
    coverage,metrics=_coverage(a,b)
    if (metrics["A_traversal_bp"],metrics["B_traversal_bp"])!=(length_a,length_b):
        raise ValueError("Traversal length mismatch in common reference partition.")
    ja,jb=breakpoint_occurrences(a,circular_a),breakpoint_occurrences(b,circular_b)
    keys=sorted(ja.keys() | jb.keys())
    junctions=[]
    for u,v in keys:
        junctions.append(dict(chrom_A=u[0],boundary_A0=u[1],retained_side_A=u[2],
                              chrom_B=v[0],boundary_B0=v[1],retained_side_B=v[2],
                              A_occurrences=ja[(u,v)],B_occurrences=jb[(u,v)]))
    same_topology=circular_a==circular_b
    metrics.update(same_reported_topology=same_topology,
        exact_normalized_traversal=same_topology and canon_a==canon_b,
        A_normalized_blocks=len(a),B_normalized_blocks=len(b),
        A_unique_junctions=len(ja),B_unique_junctions=len(jb),
        shared_unique_junctions=len(ja.keys() & jb.keys()),
        A_junction_occurrences=sum(ja.values()),B_junction_occurrences=sum(jb.values()),
        shared_junction_occurrences=sum((ja & jb).values()),
        junction_multiset_equal=ja==jb,
        junction_set_jaccard=len(ja.keys() & jb.keys())/len(keys) if keys else None)
    if metrics["exact_normalized_traversal"] and ja!=jb:
        raise ValueError("Canonical traversal agreement conflicts with junction occurrence inventory.")
    return metrics,coverage,junctions,canon_a,canon_b


def compare_paths(path_a, path_b, *, origin_a, origin_b, assembly_a, assembly_b,
                  sample_a, sample_b, confirmed):
    """Compare two selected paths under explicit compatible-input declarations."""
    if not confirmed or not sample_a or not sample_b or not sample_a.strip() or sample_a.strip()!=sample_b.strip():
        raise ValueError("Confirm the same sample for both compared inputs.")
    if assembly_a not in ASSEMBLIES or assembly_a != assembly_b:
        raise ValueError("Declare the same supported reference assembly for both inputs.")
    if origin_a not in ORIGINS or origin_b not in ORIGINS:
        raise ValueError("Declare both original coordinate origins explicitly.")
    a,b=normalize_path(path_a,origin_a),normalize_path(path_b,origin_b)
    metrics,coverage,junctions,canon_a,canon_b=compare_normalized_geometry(a,b,
        circular_a=path_a.circular,circular_b=path_b.circular,
        length_a=path_a.length_bp,length_b=path_b.length_bp)
    def side(p,origin,norm,canon):
        return dict(path_id=p.id,topology=p.topology,reported_copy_count=p.copy_count,
                    length_bp=p.length_bp,source_tokens=list(p.source_tokens),
                    coordinate_origin=origin,
                    original_fragments=fragment_positions(p,origin),
                    normalized_blocks=[_span_row(s) for s in norm],
                    canonical_blocks=[_span_row(s) for s in canon])
    return dict(schema_version=1,scope=SCOPE,reference_assembly=assembly_a,
        declared_sample=sample_a.strip(),pairing_confirmed=True,metrics=metrics,
        path_A=side(path_a,origin_a,a,canon_a),path_B=side(path_b,origin_b,b,canon_b),
        reference_multiplicity=coverage,oriented_junctions=junctions)


def build_comparison(text_a,text_b,*,path_a_id,path_b_id,caller_a,caller_b,
                     file_a,file_b,origin_a,origin_b,assembly_a,assembly_b,
                     sample_a,sample_b,confirmed,raw_sha256_a=None,raw_sha256_b=None):
    """Read compatible text and retain provenance; never infer caller identity."""
    a=parse_cycles(text_a,source=caller_a,assembly=assembly_a)
    b=parse_cycles(text_b,source=caller_b,assembly=assembly_b)
    pa=next((p for p in a.paths if p.id==path_a_id),None)
    pb=next((p for p in b.paths if p.id==path_b_id),None)
    if pa is None or pb is None:
        raise ValueError("Select an existing reported path for both inputs.")
    r=compare_paths(pa,pb,origin_a=origin_a,origin_b=origin_b,
                    assembly_a=assembly_a,assembly_b=assembly_b,sample_a=sample_a,
                    sample_b=sample_b,confirmed=confirmed)
    r["inputs"]={}
    for label,text,caller,name,raw in (("A",text_a,caller_a,file_a,raw_sha256_a),
                                       ("B",text_b,caller_b,file_b,raw_sha256_b)):
        r["inputs"][label]=dict(declared_caller=caller,file=name,raw_file_sha256=raw,
                                decoded_text_sha256=hashlib.sha256(text.encode("utf-8")).hexdigest())
    return json.loads(json.dumps(r,allow_nan=False))
