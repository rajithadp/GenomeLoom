"""Experimental shared breakpoint-port hypotheses; not exact junction evidence.

Choose a common coordinate for nearby same-side ports across different observed
links. A projected pair may not itself have been observed. Never create pairs
by a Cartesian product of endpoints. No new read evidence is implied by a
projection; union support and reference continuity require live actual records.
"""
from bisect import bisect_left, bisect_right
from collections import defaultdict

from genomeloom.breakpoint_clustering import MAX_BREAKPOINT_TOLERANCE_BP

METHOD = "Bounded shared oriented-port projection (experimental v0.1)"


def coherent_port_plan(counts, regions, tolerance):
    """Plan a deterministic projection from exact-pair counts, without truth.

    Groups are anchored at the strongest *individual* exact link count, not
    the sum of overlapping read counts. Group width is bounded, no transitive
    chaining. Preserve region and side; region-edge ports remain exact.
    Freeze both implicated groups if projection would erase a distinct-endpoint
    variant or create a reference-equivalent pair.
    """
    if type(tolerance) is not int or not 1 <= tolerance <= MAX_BREAKPOINT_TOLERANCE_BP:
        raise ValueError("Invalid coherent port tolerance.")
    strength = defaultdict(int)
    buckets = defaultdict(set)
    for pair, n in counts.items():
        if (len(pair) != 2 or tuple(sorted(pair)) != pair
                or type(n) is not int or n < 1):
            raise ValueError("Expected canonical exact pairs with positive integer counts.")
        for p in pair:
            chrom, pos, side = p
            if type(pos) is not int or side not in ("L", "R"):
                raise ValueError("Invalid breakpoint port.")
            hits = [i for i, r in enumerate(regions) if r.chrom == chrom and
                    (r.start0 <= pos < r.end0 if side == "L" else r.start0 < pos <= r.end0)]
            if len(hits) != 1:
                raise ValueError("Port outside a unique declared region.")
            r = regions[hits[0]]
            boundary = pos in (r.start0, r.end0)
            buckets[(hits[0], chrom, side, pos if boundary else None)].add(pos)
            strength[p] = max(strength[p], n)
        a,b = pair
        if a[:2] == b[:2] and a[2] != b[2]:
            raise ValueError("Reference-equivalent pair cannot be an exact variant.")
    groups = []
    owner = {}
    mapped = {}
    # Stable iteration even when a bucket has an optional boundary coordinate.
    for key, positions in sorted(buckets.items(), key=lambda item: (
            item[0][0], item[0][1], item[0][2], -1 if item[0][3] is None else item[0][3])):
        _,chrom,side,_ = key
        ordered = sorted(positions)
        remaining = set(ordered)
        for center in sorted(ordered, key=lambda x: (-strength[(chrom,x,side)],x)):
            if center not in remaining:
                continue
            near = ordered[bisect_left(ordered,center-tolerance):bisect_right(ordered,center+tolerance)]
            lo = hi = center
            members = []
            for x in sorted(near, key=lambda x:(abs(x-center),-strength[(chrom,x,side)],x)):
                if x not in remaining or max(hi,x)-min(lo,x)>tolerance:
                    continue
                members.append((chrom,x,side))
                lo,hi = min(lo,x),max(hi,x)
                remaining.remove(x)
            rep = (chrom,center,side)
            idx = len(groups)
            groups.append(dict(representative=rep,members=sorted(members),span_bp=hi-lo,
                               strongest_exact_pair_read_keys=strength[rep],protected=False))
            for p in members:
                owner[p] = idx
                mapped[p] = rep
    # Freezing can expose a new degeneracy. Each pass freezes at least one
    # previously nontrivial group, so terminates; original pairs are valid.
    while True:
        freeze = set()
        for a,b in counts:
            x,y = mapped[a],mapped[b]
            if ((a != b and x == y) or (x[:2] == y[:2] and x[2] != y[2])):
                freeze.update(owner[p] for p in (a,b) if mapped[p] != p)
        if not freeze:
            break
        for idx in freeze:
            groups[idx]["protected"] = True
            for p in groups[idx]["members"]:
                mapped[p] = p
    # Original exact pairs are intact, never fabricated combinations.
    result = {pair:tuple(sorted(mapped[p] for p in pair)) for pair in sorted(counts)}
    for a,b in counts:
        x,y = mapped[a],mapped[b]
        if (a != b and x == y) or (x[:2] == y[:2] and x[2] != y[2]):
            raise ValueError("Unsafe port projection.")
    rows = [dict(representative=list(g["representative"]),
                 members=[list(p) for p in g["members"]],span_bp=g["span_bp"],
                 strongest_exact_pair_read_keys=g["strongest_exact_pair_read_keys"],
                 protected=g["protected"]) for g in groups]
    return mapped, result, rows


def preview_from_counts(counts, regions, tolerance, *, _plan=None):
    """Saved-only plan. Bounds are NOT actual union support or graph edges."""
    _, projections, groups = _plan if _plan is not None else coherent_port_plan(counts, regions, tolerance)
    by_pair = defaultdict(list)
    for p,q in projections.items():
        by_pair[q].append(p)
    rows = []
    for q, members in sorted(by_pair.items()):
        members = sorted(members)
        rows.append(dict(boundary_a=list(q[0]),boundary_b=list(q[1]),
                         observed_exact_pair=q in counts,
                         n_exact_pairs=len(members),
                         union_lower_bound=max(counts[p] for p in members),
                         union_upper_bound=sum(counts[p] for p in members),
                         members=[dict(boundary_a=list(p[0]),boundary_b=list(p[1]),
                                       n_distinct_read_keys=counts[p]) for p in members]))
    return dict(method=METHOD,tolerance_bp=tolerance,port_groups=groups,projected_pairs=rows,
                scope="Saved exact-pair counts only; union bounds, no reference continuity or graph inference.")


def exact_pair_counts(evidence):
    if evidence["settings"].get("breakpoint_tolerance_bp",0) or "coherent_port_projection" in evidence:
        raise ValueError("Exact unprojected evidence required.")
    rows = [j for j in evidence["junction_evidence"] if j["kind"]=="variant"]
    rows += evidence["below_threshold_variant_links"]
    counts = {tuple(sorted((tuple(j["boundary_a"]),tuple(j["boundary_b"])))):j["n_distinct_read_keys"]
              for j in rows}
    if len(counts)!=len(rows):
        raise ValueError("Duplicate original exact pairs.")
    return counts
