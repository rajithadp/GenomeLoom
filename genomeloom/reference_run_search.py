"""Experimental reference-run bounded enumeration on an unchanged declared graph.

A circular variant-containing walk has one reference run per variant transition.
An open walk has one more run than variant transitions. Reference edges are
traversed, never assumed or removed. The raw atom multiplicity bound remains.
The evidence graph, native reconstruction method and saved report schema are
unchanged. Outputs belong to a separate experimental report format.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from copy import deepcopy
from dataclasses import asdict, dataclass
import hashlib

from genomeloom.reconstruction_engine import (
    SearchLimits, MAX_CHAIN_WORK, validate_graph, _json_bytes, _flip, _entry,
    _exit, _candidate, _primitive, _chain_matches,
)
from genomeloom.topology_competition import (
    canonical_open, _open_candidate, _open_chain_matches, _endpoint,
)

METHOD = "GenomeLoom experimental reference-run search v0.1"
SCOPE = (
    "Enumerate circular and exposed-port open graph walks with a reference-run "
    "bound (number of variant transitions for circles; number plus one for open "
    "walks). Traverse every declared reference edge explicitly; never insert "
    "missing edges or change evidence. Per-atom multiplicity and independent "
    "raw-edge expansion/candidate budgets remain. No abundance fitting, "
    "physical localisation, classifier or biological accuracy validation. "
    "Truncated searches do not establish absence."
)


@dataclass(frozen=True)
class ReferenceRunLimits:
    max_reference_runs: int = 4
    max_segment_occurrences: int = 3
    max_candidates: int = 300
    max_expansions: int = 100000

    def validate(self):
        SearchLimits(self.max_reference_runs, self.max_segment_occurrences,
                     self.max_candidates, self.max_expansions).validate()


def _canonical_cycle(states, edges):
    """Same ordering as native canonical_cycle, considering only minimal starts."""
    n = len(states)
    if not n or n != len(edges):
        raise ValueError("Invalid closed traversal.")
    fwd = tuple((*s, j) for s, j in zip(states, edges))
    rev = tuple((*_flip(states[i]), edges[(i-1) % n])
                for i in reversed(range(n)))
    def rotation(tokens):
        low = min(tokens)
        return min(tokens[i:] + tokens[:i] for i, t in enumerate(tokens) if t == low)
    return min(rotation(fwd), rotation(rev))


def _search(segments, junctions, adj, limits, circular, *, conditional_ends=()):
    """Iterative DFS, with circles anchored immediately after a variant edge.

    A variant-containing cycle has at least one such anchor. Restrict its variant
    entries to >= the starting oriented state; reference entries are unrestricted.
    Record closure only through a variant edge. All cyclic rotations/RC collapse
    using the original atom tokens; exact periodic laps are still excluded.

    Reference steps spend raw expansion budget but not variant budget. The
    per-atom multiplicity cap bounds every path by segments * multiplicity, even
    with a long uninterrupted reference run. No Python recursion depth dependence.
    """
    conditional_ends = frozenset(conditional_ends)
    if circular and conditional_ends:
        raise ValueError("Conditional terminals apply only to open walks.")
    if circular:
        starts = sorted({nxt for links in adj.values() for nxt, j in links
                         if junctions[j].kind == "variant"})
    else:
        starts = sorted((s, d) for s in segments for d in ("+", "-")
                        if not adj.get(_flip((s, d)), ())
                        or _flip((s, d)) in conditional_ends)
    found = set()
    stop = None
    stats = dict(expansions=0, closures_examined=0, terminal_walks_examined=0,
                 periodic_laps_skipped=0, reference_only_skipped=0,
                 duplicate_walks=0, run_pruned=0, multiplicity_pruned=0,
                 start_order_pruned=0, max_atom_occurrences_visited=0)

    def admit(tokens):
        nonlocal stop
        if tokens in found:
            stats["duplicate_walks"] += 1
        elif len(found) >= limits.max_candidates:
            stop = "Candidate_limit"
        else:
            found.add(tokens)

    completed = 0 if circular else 1
    for target in range(1 if circular else 2, limits.max_reference_runs+1):
        for start in starts:
            if stop:
                break
            states = [start]
            edges = []
            counts = Counter({start[0]: 1})
            variants = 0
            stack = [iter(adj.get(start, ()))]
            terminal_examined = [False]
            stats["max_atom_occurrences_visited"] = max(stats["max_atom_occurrences_visited"], 1)
            while stack and not stop:
                # A conditional terminal can also have outgoing links. Admit its
                # endpoint once per DFS frame, but continue traversing its links.
                first_visit = not terminal_examined[-1]
                terminal_examined[-1] = True
                if (not circular and first_visit and
                        (not adj.get(states[-1], ()) or states[-1] in conditional_ends)):
                    stats["terminal_walks_examined"] += 1
                    if variants and variants + 1 == target:
                        admit(canonical_open(tuple(states), tuple(edges)))
                    elif not variants:
                        stats["reference_only_skipped"] += 1
                if stop:
                    break
                nxt_j = next(stack[-1], None)
                if nxt_j is None:
                    stack.pop()
                    terminal_examined.pop()
                    if stack:
                        counts[states.pop()[0]] -= 1
                        variants -= int(junctions[edges.pop()].kind == "variant")
                    continue
                if stats["expansions"] >= limits.max_expansions:
                    stop = "Expansion_limit"
                    break
                stats["expansions"] += 1
                nxt, j = nxt_j
                variant = junctions[j].kind == "variant"
                n_variants = variants + int(variant)
                if circular and variant and nxt < start:
                    stats["start_order_pruned"] += 1
                    continue
                if circular and variant and nxt == start:
                    stats["closures_examined"] += 1
                    # Closure returns to the first occurrence, not an extra visit.
                    if n_variants == target:
                        tokens = _canonical_cycle(states, tuple(edges) + (j,))
                        if _primitive(tokens):
                            admit(tokens)
                        else:
                            stats["periodic_laps_skipped"] += 1
                    elif n_variants > target:
                        stats["run_pruned"] += 1
                if stop:
                    break
                # A circular extension needs room for a further variant closure.
                # An open extension includes the final, possibly partial, run.
                if n_variants >= target:
                    stats["run_pruned"] += 1
                    continue
                if counts[nxt[0]] >= limits.max_segment_occurrences:
                    stats["multiplicity_pruned"] += 1
                    continue
                states.append(nxt)
                edges.append(j)
                counts[nxt[0]] += 1
                variants = n_variants
                stats["max_atom_occurrences_visited"] = max(stats["max_atom_occurrences_visited"], len(states))
                stack.append(iter(adj.get(nxt, ())))
                terminal_examined.append(False)
        if stop:
            break
        completed = target
    # Conditional termination permits a candidate and its extended prefix to
    # coexist. Their corresponding outgoing tokens may be None vs a string.
    # Preserve the original ordering in the default (non-conditional) search.
    ordered = (sorted(found, key=lambda t: tuple((s, d, j or "") for s, d, j in t))
               if conditional_ends else sorted(found))
    return ordered, starts, dict(
        status="Truncated" if stop else "Complete_within_declared_bounds",
        stop_reason=stop, completed_reference_run_bound=completed, **stats,
        scope="Increasing exact run-count layers share one budget; raw oriented edges consume expansion budget including repeated work and reference transitions."
    )


def _conditional_end_states(segments, adj, ports):
    """Resolve explicit (segment ID, L/R) connected-port hypotheses."""
    if not isinstance(ports, (tuple, list)):
        raise ValueError("Conditional terminal ports must be a list or tuple.")
    ends = set()
    for port in ports:
        if not isinstance(port, (tuple, list)) or len(port) != 2:
            raise ValueError("Conditional terminal port requires segment ID and side.")
        sid, side = port
        if not isinstance(sid, str) or sid not in segments or side not in ("L", "R"):
            raise ValueError("Unknown conditional terminal port.")
        state = (sid, "-" if side == "L" else "+")
        if state in ends:
            raise ValueError("Duplicate conditional terminal port.")
        if not adj.get(state, ()):
            raise ValueError("Conditional terminal port is already exposed.")
        ends.add(state)
    return frozenset(ends)


def reconstruct_reference_runs(graph, limits=ReferenceRunLimits(), *, regions=None,
                               conditional_terminal_ports=None):
    """Separate report. Default behavior/schema remain exactly unchanged.

    Explicit connected-port hypotheses are experimental, not physical ends.
    Open walks may terminate at these ports AND may traverse their edges.
    Circular search and all structural/search bounds remain unchanged.
    """
    limits.validate()
    segments, junctions, adj, chains = validate_graph(graph)
    graph_digest = hashlib.sha256(_json_bytes(graph)).hexdigest()
    boundaries = (None if regions is None else
                  {(r["chrom"], r[k], d) for r in regions
                   for k, d in (("start0", "L"), ("end0", "R"))})
    ct, _, cs = _search(segments, junctions, adj, limits, True)
    opt_in = conditional_terminal_ports is not None
    conditional_ends = (_conditional_end_states(segments, adj, conditional_terminal_ports)
                        if opt_in else frozenset())
    ot, starts, os = _search(segments, junctions, adj, limits, False,
                             conditional_ends=conditional_ends)
    circles = [_candidate(t, segments, junctions, graph["assembly"]) for t in ct]
    opens = [_open_candidate(t, segments, junctions, graph["assembly"], boundaries) for t in ot]
    for rows, circular in ((circles, True), (opens, False)):
        if len({c["id"] for c in rows}) != len(rows):
            raise ValueError("Generated candidate ID collision.")
        for c in rows:
            c["reference_run_occurrences"] = c["variant_junction_occurrences"] + int(not circular)
            if not 1 <= c["reference_run_occurrences"] <= limits.max_reference_runs:
                raise ValueError("Reference-run bound violated.")
    work = 2 * sum(len(t) for t in ct + ot) * sum(len(c.states) for c in chains.values())
    compared = bool(chains) and work <= MAX_CHAIN_WORK
    status = ("Not_supplied" if not chains else "Compared_explored_candidates" if compared
              else "Not_assessed_work_limit")
    assignments = []
    hits = defaultdict(list)
    for k, chain in sorted(chains.items()):
        ci = sorted(c["id"] for t, c in zip(ct, circles) if _chain_matches(t, chain)) if compared else None
        oi = sorted(c["id"] for t, c in zip(ot, opens) if _open_chain_matches(t, chain)) if compared else None
        assignments.append(dict(chain_id=k, circular_ids=ci, open_ids=oi))
        if compared:
            for i in ci + oi:
                hits[i].append(k)
    for rows in (circles, opens):
        for c in rows:
            ids = hits[c["id"]] if compared else None
            c["chain_compatibility"] = dict(status=status, matched_chain_ids=ids,
                n_matched_chains=None if ids is None else len(ids))
        rows.sort(key=lambda c:(-(c["chain_compatibility"]["n_matched_chains"] or 0),
                                c["reference_run_occurrences"], c["fragment_occurrences"], c["id"]))
    result = dict(schema_version=1, method=METHOD, scope=SCOPE, source_graph=deepcopy(graph),
        graph_sha256=graph_digest, limits=asdict(limits), circular_search=cs, open_search=os,
        both_searches_complete_within_bounds=(
            cs["status"]==os["status"]=="Complete_within_declared_bounds"),
        exposed_ports=[_endpoint(_entry(s), segments, boundaries) for s in starts
                       if not adj.get(_flip(s), ())],
        n_circular_candidates=len(circles), n_open_candidates=len(opens),
        circular_candidates=circles, open_candidates=opens,
        chain_comparison=dict(status=status, work_upper_bound=work, assignments=assignments),
        full_lap_embedding="Not_assessed_in_this_experimental_report",
        physical_localisation="Not_assessed")
    if opt_in:
        eligible = {tuple(_entry(_flip(s))) for s in conditional_ends}
        result.update(
            method="GenomeLoom experimental conditional-terminal reference-run search v0.1",
            scope=SCOPE + " Open endpoints may additionally use explicitly supplied connected-port hypotheses; these are not confirmed molecular termini.",
            terminal_policy="Exposed_or_explicit_conditional_ports",
            conditional_terminal_ports=[_endpoint(p, segments, boundaries)
                                        for p in sorted(eligible)],
            eligible_terminal_ports=[_endpoint(_entry(s), segments, boundaries)
                                     for s in starts])
        for c in opens:
            c["terminal_eligibility"] = {
                label: ("Conditional" if (c[label]["segment"], c[label]["side"]) in eligible
                        else "Exposed")
                for label in ("start_port", "end_port")}
    return result


def refinement_witness(candidate, graph, limits, *, circular, enumeration=None):
    """Lift an original traversal into a refined graph using only declared edges.

    Verifies exact coordinate tiling, original transition kinds, exposure of
    open ends and both structural bounds. This is a feasibility witness, not a
    new inferred path. A feasible path not emitted by a truncated search is
    explicitly distinguished from an impossible path.
    """
    limits.validate()
    segments, junctions, adj, _ = validate_graph(graph)
    by_chrom = defaultdict(list)
    for s in segments.values():
        by_chrom[s.chrom].append(s)
    fragments = candidate["fragments"]
    states, required = [], []
    def fail(reason, **details):
        return dict(candidate_id=candidate["id"], status=reason, feasible=False,
                    emitted=None, **details)
    for i, f in enumerate(fragments):
        a,b,d = f["start0"], f["end0"], f["orientation"]
        parts = sorted((s for s in by_chrom[f["chromosome"]]
                        if a <= s.start0 and s.end0 <= b), key=lambda s:s.start0)
        if (not parts or parts[0].start0 != a or parts[-1].end0 != b or
                any(x.end0 != y.start0 for x,y in zip(parts,parts[1:])) or d not in ("+","-")):
            return fail("Reference_interval_not_exactly_tiled", fragment_occurrence=i+1)
        if d == "-":
            parts.reverse()
        states.extend((s.id,d) for s in parts)
        required.extend(["reference"]*(len(parts)-1))
        if circular or i < len(fragments)-1:
            required.append(f["junction_kind"])
    if len(required) != len(states) - int(not circular):
        raise ValueError("Malformed source traversal.")
    edges = []
    for a,b,kind in zip(states, states[1:]+(states[:1] if circular else []), required):
        matches = [j for n,j in adj.get(a,()) if n==b and junctions[j].kind==kind]
        if len(matches) != 1:
            return fail("Required_transition_not_declared", from_state=list(a),
                        to_state=list(b), required_kind=kind)
        edges.append(matches[0])
    count = sum(junctions[j].kind=="variant" for j in edges)
    runs = count + int(not circular)
    atoms = len(states)
    repeat = max(Counter(s for s,_ in states).values())
    details = dict(reconstructed_atom_occurrences=atoms, reference_run_occurrences=runs,
                   max_atom_multiplicity=repeat, source_atom_occurrences=candidate["fragment_occurrences"])
    if not count:
        return fail("No_variant_transition", **details)
    if not circular and (adj.get(_flip(states[0]),()) or adj.get(states[-1],())):
        return fail("Original_open_end_no_longer_exposed", **details)
    if runs > limits.max_reference_runs:
        return fail("Reference_run_limit", **details)
    if repeat > limits.max_segment_occurrences:
        return fail("Atom_multiplicity_limit", **details)
    tokens = _canonical_cycle(states, edges) if circular else canonical_open(tuple(states), tuple(edges))
    if circular and not _primitive(tokens):
        return fail("Periodic_lap", **details)
    emitted = None
    if enumeration is not None:
        emitted = tokens in enumeration
    return dict(candidate_id=candidate["id"], status="Feasible", feasible=True,
                emitted=emitted, **details, canonical_tokens=[list(t) for t in tokens])
