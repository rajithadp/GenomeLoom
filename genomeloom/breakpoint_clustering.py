"""Deterministic, bounded grouping of observed split-alignment breakends.

A cluster represents a coordinate hypothesis, not proof of one biological SV.
All support sets are actual read keys supplied by the detailed-record extractor.
"""
from collections import defaultdict

MAX_BREAKPOINT_TOLERANCE_BP = 100
CLUSTER_METHOD = "Support-ordered greedy clustering with bounded endpoint spans"


def _oriented(pair):
    return tuple(sorted(pair, key=lambda p: (p[0], p[2], p[1])))


def cluster_variant_links(support, regions, tolerance):
    """Return original-pair -> observed representative and cluster provenance.

    Rank by exact distinct-read support, then coordinates. Each cluster's span
    at BOTH oriented endpoints must stay within tolerance (no transitive
    chaining). Clusters cannot cross declared regions or orientations.
    The representative is the strongest original pair, never a new midpoint.
    """
    if type(tolerance) is not int or not 1 <= tolerance <= MAX_BREAKPOINT_TOLERANCE_BP:
        raise ValueError("Invalid breakpoint clustering tolerance.")
    # Grid lookup restricts comparison to representatives within tolerance.
    # A representative is fixed for the lifetime of a cluster.
    buckets = defaultdict(list)
    clusters = []
    mapping = {}
    width = tolerance + 1

    def region_id(p):
        chrom, pos, side = p
        for i, r in enumerate(regions):
            if r.chrom == chrom and (r.start0 < pos <= r.end0 if side == "R"
                                      else r.start0 <= pos < r.end0):
                return i
        raise ValueError("Observed breakpoint lies outside declared regions.")

    for pair in sorted(support, key=lambda p: (-len(support[p]), p)):
        a, b = _oriented(pair)
        # Coincident, same-side endpoints cannot be unambiguously projected
        # onto two distinct endpoints; keep them separate.
        group = (a[0], a[2], region_id(a), b[0], b[2], region_id(b), a == b)
        x, y = a[1], b[1]
        i, j = x // width, y // width
        feasible = []
        for u in range(i - 1, i + 2):
            for v in range(j - 1, j + 2):
                for idx in buckets[group, u, v]:
                    c = clusters[idx]
                    lo_x, hi_x, lo_y, hi_y = c["bounds"]
                    if (max(hi_x, x) - min(lo_x, x) <= tolerance and
                            max(hi_y, y) - min(lo_y, y) <= tolerance):
                        rx, ry = c["positions"]
                        feasible.append((max(abs(x-rx), abs(y-ry)),
                                         abs(x-rx)+abs(y-ry), idx))
        if feasible:
            idx = min(feasible)[2]
            c = clusters[idx]
        else:
            idx = len(clusters)
            c = dict(representative=pair, positions=(x, y),
                     bounds=(x, x, y, y), members=[], keys=set())
            clusters.append(c)
            buckets[group, i, j].append(idx)
        lo_x, hi_x, lo_y, hi_y = c["bounds"]
        c["bounds"] = (min(lo_x,x), max(hi_x,x), min(lo_y,y), max(hi_y,y))
        c["members"].append(pair)
        c["keys"].update(support[pair])
        mapping[pair] = c["representative"]

    return mapping, sorted(clusters, key=lambda c: c["representative"])


def project_link(x, y, pair, representative):
    """Project a directed observed transition, preserving endpoint identity."""
    raw, rep = _oriented(pair), _oriented(representative)
    if x == raw[0] and y == raw[1]:
        return rep
    if y == raw[0] and x == raw[1]:
        return rep[::-1]
    raise ValueError("Directed observation does not match its original pair.")
