"""Exact additive structural aliases on a single replayed circular graph.

This is a finite integer witness audit, not a population mixture fit.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from itertools import combinations
import hashlib

from genomeloom.reconstruction_engine import validate_graph, _json_bytes

SCOPE = (
    "Within one emitted circular candidate inventory, compare raw integer occurrence vectors "
    "of every graph segment and every junction (including reference junctions). Report exact "
    "equal vectors, one-component integer multiples and sums of two distinct candidate "
    "vectors with positive bounded integer coefficients. Chain compatibility is a set union "
    "comparison, not a read assignment, joint likelihood or chain multiplicity model. "
    "Exact algebraic aliases show limitations of these summaries, not equivalent physical "
    "molecules or evidence that components coexist. No depth fitting, ranking change, "
    "open candidate competition, cross-graph merging, truth access or biological classification. "
    "Absence of a witness does not establish identifiability."
)
MAX_OPERATIONS = 20_000_000
MAX_RELATIONS = 5_000
COEFFICIENT_BOUND = 3


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def circular_aliases(evidence, report):
    """Fixed bounded audit; caller must independently replay the saved report first."""
    graph = evidence["graph"]
    _check(graph == report["source_graph"] and
           report["graph_sha256"] == hashlib.sha256(_json_bytes(graph)).hexdigest(),
           "Evidence and graph identity differ.")
    segments, junctions, _, chains = validate_graph(graph)
    sids, jids = sorted(segments), sorted(junctions)
    search = report["circular_search"]["status"]
    _check(search in ("Complete_within_declared_bounds", "Truncated"), "Unknown search status.")
    candidates = report["circular_candidates"]
    _check(len(candidates) == report["n_circular_candidates"] and
           len({c["id"] for c in candidates}) == len(candidates), "Candidate inventory differs.")
    chain_status = report["chain_comparison"]["status"]
    _check(chain_status in ("Not_supplied", "Compared_explored_candidates", "Not_assessed_work_limit"),
           "Unknown chain comparison status.")
    assessed = chain_status == "Compared_explored_candidates"
    _check((chain_status == "Not_supplied") == (not chains), "Chain supply status differs.")
    chain_rows = evidence.get("chain_evidence", [])
    by_chain = {r["chain_id"]: r for r in chain_rows}
    _check(len(by_chain) == len(chain_rows) and set(by_chain) == set(chains),
           "Chain evidence inventory differs.")
    graph_chains = {r["id"]: r for r in graph.get("chains", [])}
    for cid, row in by_chain.items():
        raw = graph_chains[cid]
        _check(row["segments"] == raw["segments"] and row["junctions"] == raw["junctions"] and
               row["n_transitions"] == len(raw["junctions"]) and
               type(row["n_distinct_read_keys"]) is int and row["n_distinct_read_keys"] > 0,
               "Chain geometry or read support differs.")
    assignments = report["chain_comparison"]["assignments"]
    _check(len(assignments) == len(chains) and {a["chain_id"] for a in assignments} == set(chains),
           "Chain assignment inventory differs.")
    ids = {c["id"] for c in candidates}
    hits = defaultdict(set)
    for a in assignments:
        matches = a["circular_ids"]
        if assessed:
            _check(isinstance(matches, list) and set(matches) <= ids and
                   len(set(matches)) == len(matches), "Invalid chain assignment.")
            for cid in matches:
                hits[cid].add(a["chain_id"])
        else:
            _check(matches is None, "Unassessed chain has matches.")
    profiles = {}
    index = defaultdict(list)
    for c in sorted(candidates, key=lambda x: x["id"]):
        cid = c["id"]
        m = Counter(f["segment_id"] for f in c["fragments"])
        j = Counter(f["outgoing_junction"] for f in c["fragments"])
        _check(dict(m) == c["segment_multiplicities"] and set(m) <= set(sids) and
               dict(j) == c["junction_multiplicities"] and set(j) <= set(jids) and
               sum(m.values()) == sum(j.values()) > 0, "Invalid circular multiplicities.")
        _check(all((f["chromosome"], f["start0"], f["end0"]) ==
                   (segments[f["segment_id"]].chrom, segments[f["segment_id"]].start0,
                    segments[f["segment_id"]].end0) and
                   f["junction_kind"] == junctions[f["outgoing_junction"]].kind
                   for f in c["fragments"]), "Fragment geometry differs.")
        _check(c["traversal_length_bp"] == sum(segments[s].length*n for s,n in m.items()) and
               c["reference_run_occurrences"] == sum(n for k,n in j.items() if junctions[k].kind == "variant"),
               "Traversal length or run count differs.")
        expected = sorted(hits[cid]) if assessed else None
        comp = c["chain_compatibility"]
        _check(comp["status"] == chain_status and comp["matched_chain_ids"] == expected and
               comp["n_matched_chains"] == (len(expected) if assessed else None),
               "Candidate chain compatibility differs.")
        vector = tuple(m[s] for s in sids) + tuple(j[k] for k in jids)
        index[vector].append(cid)
        profiles[cid] = dict(candidate_id=cid, occurrence_vector=list(vector), matched_chain_ids=expected,
                             traversal_length_bp=c["traversal_length_bp"],
                             reference_run_occurrences=c["reference_run_occurrences"])

    n = len(profiles)
    cap = COEFFICIENT_BOUND
    work = (n*cap + n*(n-1)//2*cap**2)*max(1, len(sids)+len(jids))
    base = dict(schema_version=1, scope=SCOPE, graph_sha256=report["graph_sha256"],
                sample=graph["sample"], assembly=graph["assembly"],
                settings=dict(coefficient_bound=cap, max_operations=MAX_OPERATIONS,
                              max_relations=MAX_RELATIONS),
                circular_search_status=search, chain_comparison_status=chain_status,
                n_candidates=n, n_distinct_vectors=len(index),
                n_chains=len(chains), n_multi_transition_chains=sum(
                    r["n_transitions"] > 1 for r in by_chain.values()),
                segment_ids=sids, junction_ids=jids,
                junction_kinds=[junctions[j].kind for j in jids],
                chains=sorted(chain_rows, key=lambda r:r["chain_id"]),
                profiles=list(profiles.values()), work_upper_bound=work,
                physical_localisation="Not_assessed", relations=[])
    if not n:
        return dict(base, status="No_emitted_circular_candidates", n_relations=0)
    if work > MAX_OPERATIONS:
        return dict(base, status="Not_assessed_work_limit", n_relations=0)
    relations = base["relations"]
    vectors = {k:tuple(v["occurrence_vector"]) for k,v in profiles.items()}

    def add(target, parts, kind):
        if target in {c for c,_ in parts}:
            return True
        if kind == "Equal_vector" and target < parts[0][0]:
            return True  # one unordered witness, no duplicate reverse
        if len(relations) >= MAX_RELATIONS:
            return False
        if assessed:
            lhs = hits[target]
            rhs = set().union(*(hits[c] for c,_ in parts))
            only_target, only_components = sorted(lhs-rhs), sorted(rhs-lhs)
            status = ("Same_reported_chain_compatibility_union" if lhs==rhs else
                      "Different_reported_chain_compatibility_union")
        else:
            only_target = only_components = None
            status = chain_status
        relations.append(dict(target_id=target, kind=kind,
            components=[dict(candidate_id=c, coefficient=k) for c,k in parts],
            chain_status=status, target_only_chain_ids=only_target,
            component_only_chain_ids=only_components))
        return True

    def search_relations():
        for cid,v in vectors.items():
            for k in range(1,cap+1):
                for t in index.get(tuple(k*x for x in v), ()):
                    if not add(t, [(cid,k)], "Equal_vector" if k==1 else "Integer_multiple"):
                        return False
        for a,b in combinations(vectors,2):
            for i in range(1,cap+1):
                for j in range(1,cap+1):
                    v = tuple(i*x+j*y for x,y in zip(vectors[a],vectors[b]))
                    for t in index.get(v, ()):
                        if not add(t, [(a,i),(b,j)], "Two_component_sum"):
                            return False
        return True

    complete = search_relations()
    return dict(base, status="Complete_within_declared_audit_bounds" if complete else
                "Truncated_relation_limit", n_relations=len(relations))
