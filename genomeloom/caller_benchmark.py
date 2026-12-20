"""Exploratory concordance, not a caller accuracy or physical topology test."""
from collections import Counter, deque
from dataclasses import asdict

from .architecture_compare import (
    Span, normalize_path, normalize_spans, breakpoint_occurrences, _coverage,
    compare_normalized_geometry,
)
from .bam_reconstruction import _port_in_regions

ORIGINS = ("0-based inclusive", "1-based inclusive")
SCOPE = ("Saved-report geometric concordance only; neither caller is ground truth. "
         "Specimen identity, reference sequence identity and physical topology are unverified.")
MAX_PAIR_COMPARISONS = 1_000_000
MAX_PATH_WORK = 5_000_000


def pair(a, b):
    return tuple(sorted((tuple(a), tuple(b))))


def aa_port(vertex, origin):
    """Native AA included-base signs -> GL interbase segment-boundary sides."""
    if origin not in ORIGINS or vertex.external or vertex.side not in ("+", "-"):
        raise ValueError("Invalid internal AA vertex or coordinate origin.")
    pos = vertex.position - int(origin == ORIGINS[1]) + int(vertex.side == "+")
    if pos < 0:
        raise ValueError("AA coordinate precedes reference.")
    return vertex.chrom, pos, "L" if vertex.side == "-" else "R"


def path_pairs(spans, circular):
    # architecture_compare uses retained sequence sides, not segment boundaries.
    def flip(p):
        return p[0], p[1], "R" if p[2] == "L" else "L"
    return {pair(flip(a), flip(b)) for a, b in breakpoint_occurrences(spans, circular)}


def endpoint_distance(a, b):
    """Both endpoint coordinates and both boundary sides must agree."""
    distances = [
        max(abs(x[1] - y[1]) for x, y in zip(a, other))
        for other in (b, b[::-1])
        if all(x[0] == y[0] and x[2] == y[2] for x, y in zip(a, other))
    ]
    return min(distances, default=None)


def compatible_pairs(left, right, tolerance):
    if len(left) * len(right) > MAX_PAIR_COMPARISONS:
        raise ValueError("Junction comparison exceeds work bound.")
    rows = []
    for a in sorted(set(left)):
        for b in sorted(set(right)):
            distance = endpoint_distance(a, b)
            if distance is not None and distance <= tolerance:
                rows.append(dict(aa_pair=a, gl_pair=b, distance_bp=distance))
    return rows


def match_junctions(left, right, tolerance):
    """Deterministic maximum-cardinality assignment, not a unique truth mapping."""
    rows = compatible_pairs(left, right, tolerance)
    adjacency = {}
    for row in rows:
        adjacency.setdefault(row["aa_pair"], []).append(row["gl_pair"])
    # Iterative augmenting paths avoid recursion-depth-dependent results.
    a_to_b, b_to_a = {}, {}
    for start in sorted(adjacency):
        queue, seen_a, previous_b = deque([start]), {start}, {}
        end = None
        while queue and end is None:
            a = queue.popleft()
            for b in adjacency[a]:
                if b in previous_b:
                    continue
                previous_b[b] = a
                if b not in b_to_a:
                    end = b
                    break
                nxt = b_to_a[b]
                if nxt not in seen_a:
                    seen_a.add(nxt)
                    queue.append(nxt)
        while end is not None:
            a = previous_b[end]
            old = a_to_b.get(a)
            a_to_b[a], b_to_a[end] = end, a
            end = old
    return dict(aa_count=len(set(left)), gl_count=len(set(right)),
                aa_any_match=len(adjacency), gl_any_match=len({r["gl_pair"] for r in rows}),
                one_to_one_count=len(a_to_b), compatible_pairs=rows,
                one_to_one_assignment=[
                    dict(aa_pair=a, gl_pair=b, distance_bp=endpoint_distance(a, b))
                    for a, b in sorted(a_to_b.items())])


def circular_distance(a, b):
    """Equal block count/order/multiplicity, rotation and whole traversal reversal."""
    a, b = tuple(a), tuple(b)
    if not a or len(a) != len(b):
        return None
    if 2 * len(a)**2 > MAX_PATH_WORK:
        raise ValueError("Circular comparison exceeds work bound.")
    best = None
    for seq in (b, tuple(s.reversed() for s in reversed(b))):
        for i in range(len(seq)):
            rotated = seq[i:] + seq[:i]
            if all(x.chrom == y.chrom and x.orientation == y.orientation
                   for x, y in zip(a, rotated)):
                d = max(max(abs(x.start0-y.start0), abs(x.end0-y.end0))
                        for x, y in zip(a, rotated))
                best = d if best is None else min(best, d)
    return best


def footprint(a, b):
    """Unique reference coverage only; pooled candidates are not a mixture."""
    if not a and not b:
        x = y = common = 0
    else:
        _, m = _coverage(a, b)
        x, y, common = (m[k] for k in ("A_unique_reference_bp",
                                    "B_unique_reference_bp", "shared_unique_reference_bp"))
    return dict(aa_bp=x, other_bp=y, shared_bp=common,
                fraction_aa_covered=common/x if x else None,
                fraction_other_covered=common/y if y else None,
                jaccard=common/(x+y-common) if x+y-common else None)


def region_span(r):
    return Span(r["chrom"], r["start0"], r["end0"], "+")


def build_benchmark(cycles, graph, reports, discovery, regions, evaluation_bp=10):
    if type(evaluation_bp) is not int or not 0 <= evaluation_bp <= 1000:
        raise ValueError("Evaluation tolerance must be an integer from 0 to 1000 bp.")
    seeds = [region_span(r) for r in discovery["discovered_regions"]]
    scan = [region_span(asdict(r)) for r in regions]
    graph_edges = [e for e in graph.breakpoint_edges
                   if e.kind == "discordant" and not e.start.external and not e.end.external]
    results = []
    for origin in ORIGINS:
        shift = int(origin == ORIGINS[1])
        intervals = [Span(x.chrom, x.start-shift, x.end-shift+1, "+") for x in cycles.intervals]
        if any(s.start0 < 0 or s.end0 <= s.start0 for s in intervals):
            raise ValueError("Invalid AA interval in coordinate scenario.")
        paths = [(p, normalize_path(p, origin)) for p in cycles.paths]
        circular = [(p, s) for p, s in paths if p.circular]
        aa_all = [x for _, s in paths for x in s]
        aa_circular = [x for _, s in circular for x in s]
        inventories = {
            "graph": {pair(aa_port(e.start, origin), aa_port(e.end, origin)) for e in graph_edges},
            "all_paths": set().union(*(path_pairs(s, p.circular) for p, s in paths)),
            "cyclic_paths": set().union(*(path_pairs(s, True) for _, s in circular)),
        }
        eligible = {k: {p for p in v if all(_port_in_regions(x, regions) for x in p)}
                    for k, v in inventories.items()}
        scenarios = []
        for t, report in sorted(reports.items()):
            ev = report["bam_evidence"]
            accepted = {pair(j["boundary_a"], j["boundary_b"])
                        for j in ev["junction_evidence"] if j["kind"] == "variant"}
            below = {pair(j["boundary_a"], j["boundary_b"])
                     for j in ev["below_threshold_variant_links"]}
            if accepted & below:
                raise ValueError("Accepted and below-threshold inventories overlap.")
            gl_paths = [(c, normalize_spans(
                [Span(f["chromosome"], f["start0"], f["end0"], f["orientation"])
                 for f in c["fragments"]], True, expected_length=c["traversal_length_bp"]))
                for c in report["candidates"]]
            work = sum((len(a)+len(b)) + (2*len(a)**2 if len(a)==len(b) else 0)
                       for _, a in circular for _, b in gl_paths)
            if work > MAX_PATH_WORK:
                raise ValueError("Architecture comparison exceeds aggregate work bound.")
            gl_footprint = [x for _, s in gl_paths for x in s]
            comparisons = {}
            for k, target in eligible.items():
                exact = match_junctions(target, accepted, 0)
                near = match_junctions(target, accepted, evaluation_bp)
                near_accepted = {r["aa_pair"] for r in near["compatible_pairs"]}
                below_rows = compatible_pairs(target-near_accepted, below, evaluation_bp)
                near_below = {r["aa_pair"] for r in below_rows}
                comparisons[k] = dict(exact=exact, fixed_tolerance=near,
                                      below_only_pairs=below_rows,
                                      aa_near_accepted=len(near_accepted),
                                      aa_near_below_only=len(near_below),
                                      aa_neither=len(target-near_accepted-near_below))
            pairs = []
            for p, a in circular:
                for c, b in gl_paths:
                    d = circular_distance(a, b)
                    m, *_ = compare_normalized_geometry(
                        a, b, circular_a=True, circular_b=True,
                        length_a=p.length_bp, length_b=c["traversal_length_bp"])
                    if (d == 0) != m["exact_normalized_traversal"]:
                        raise ValueError("Exact canonical and distance comparison disagree.")
                    pairs.append(dict(aa_path_id=p.id, gl_candidate_id=c["id"],
                                      aa_length_bp=p.length_bp, gl_length_bp=c["traversal_length_bp"],
                                      max_endpoint_distance_bp=d,
                                      within_fixed_tolerance=d is not None and d <= evaluation_bp,
                                      **m))
            scenarios.append(dict(clustering_bp=t, graph_sha256=report["graph_sha256"],
                                  search=report["search"], accepted_variant_pairs=sorted(accepted),
                                  below_threshold_variant_pairs=sorted(below),
                                  n_candidates=len(gl_paths), junction_comparisons=comparisons,
                                  circular_footprint=footprint(aa_circular, gl_footprint),
                                  architecture_pairs=pairs))
        results.append(dict(origin=origin,
                            aa_paths=[dict(id=p.id, circular=p.circular, length_bp=p.length_bp,
                                           normalized_spans=[asdict(x) for x in s])
                                      for p,s in paths],
                            aa_graph_raw_counts=dict(Counter(e.kind for e in graph.edges)),
                            aa_internal_discordant_raw_count=len(graph_edges),
                            aa_pair_inventories={k: sorted(v) for k,v in inventories.items()},
                            aa_eligible_pair_inventories={k: sorted(v) for k,v in eligible.items()},
                            region_footprints=[
                                dict(aa_inventory=k, other_inventory=n, **footprint(v, w))
                                for k, v in (("intervals", intervals), ("all_paths", aa_all),
                                             ("cyclic_paths", aa_circular))
                                for n, w in (("discovered_seeds", seeds), ("padded_scan", scan))],
                            scenarios=scenarios))
    return dict(schema_version=1, scope=SCOPE, evaluation_bp=evaluation_bp,
                coordinate_system="0-based half-open spans; interbase segment L/R boundaries",
                origin_scenarios=results)
