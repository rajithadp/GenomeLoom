"""Non-destructive packaging of independently bounded primary and conditional searches."""
from __future__ import annotations

from copy import deepcopy
import hashlib
import json

from genomeloom.conditional_terminals import replay_conditional_terminals

METHOD = "GenomeLoom experimental supplemental terminal inventory v1"
COMPLETE = "Complete_within_declared_bounds"


def _candidate_index(report, topology):
    rows = report[f"{topology}_candidates"]
    ids = {c["id"]: c for c in rows}
    if len(ids) != len(rows) or len(rows) != report[f"n_{topology}_candidates"]:
        raise ValueError(f"Invalid {topology} candidate inventory.")
    return ids


def _structural_payload(candidate):
    # Chain annotations can depend on the independent report's work budget.
    # Conditional eligibility is an annotation rather than path geometry.
    return {k:v for k,v in candidate.items()
            if k not in ("chain_compatibility", "terminal_eligibility")}


def _assemble(bounded, conditional):
    """Package verified reports; the primary is not reranked or modified."""
    primary, extra = bounded["report"], conditional["report"]
    if bounded["evidence"] != conditional["evidence"]:
        raise ValueError("Evidence changed.")
    for key in ("source_graph", "graph_sha256", "limits", "exposed_ports", "circular_search"):
        if primary[key] != extra[key]:
            raise ValueError(f"Primary and conditional reports differ in {key}.")
    if extra.get("terminal_policy") != "Exposed_or_explicit_conditional_ports":
        raise ValueError("Expected the opt-in conditional terminal search.")
    pc, ec = (_candidate_index(r,"circular") for r in (primary,extra))
    if pc.keys() != ec.keys() or any(
        _structural_payload(c) != _structural_payload(ec[k]) for k,c in pc.items()
    ):
        raise ValueError("Circular structural inventory changed.")
    po, eo = (_candidate_index(r,"open") for r in (primary,extra))
    shared = [k for k in po if k in eo]
    missing = [k for k in po if k not in eo]
    if any(_structural_payload(po[k]) != _structural_payload(eo[k]) for k in shared):
        raise ValueError("Shared open candidate geometry changed.")
    if missing and primary["open_search"]["status"] == extra["open_search"]["status"] == COMPLETE:
        raise ValueError("Complete conditional search omitted primary candidates.")

    additions = []
    for rank, candidate in enumerate(extra["open_candidates"],1):
        if candidate["id"] in po:
            continue
        labels = candidate["terminal_eligibility"]
        if (set(labels) != {"start_port","end_port"} or
                any(v not in ("Conditional","Exposed") for v in labels.values())):
            raise ValueError("Invalid terminal eligibility annotations.")
        additions.append(dict(conditional_report_rank=rank,
                              has_conditional_terminal="Conditional" in labels.values(),
                              candidate=deepcopy(candidate)))
    limits = primary["limits"]
    if len(po) > limits["max_candidates"] or len(eo) > limits["max_candidates"]:
        raise ValueError("Open candidate cap exceeded.")
    ps, es = primary["open_search"], extra["open_search"]
    if not all(0 <= s["expansions"] <= limits["max_expansions"] for s in (ps,es)):
        raise ValueError("Open expansion cap exceeded.")
    return dict(
        schema_version=1, method=METHOD,
        validation_status="Posthoc_RCV1_development_not_independently_validated",
        scope="Separate primary and conditional open searches; preserve all primary candidates and append only distinct candidates actually emitted by the conditional search. No combined rank, physical topology call, terminal trimming, graph change or new traversal algorithm.",
        physical_localisation="Not_assessed",
        primary=deepcopy(bounded),
        supplemental=dict(
            conditional_policy=deepcopy(conditional["policy"]),
            open_search=deepcopy(es),
            circular_search=deepcopy(extra["circular_search"]),
            chain_comparison=dict(status=extra["chain_comparison"]["status"],
                                  work_upper_bound=extra["chain_comparison"]["work_upper_bound"],
                                  scope="Original conditional report only"),
            source_open_count=len(eo),
            shared_primary_open_ids=shared,
            primary_open_ids_not_emitted_by_conditional=missing,
            additions=additions,
            ranking="Within-conditional-report rank; not compared with primary ranks",
        ),
        inventory=dict(primary_circles=len(pc),primary_opens=len(po),
                       conditional_source_opens=len(eo),shared_opens=len(shared),
                       primary_not_emitted_by_conditional=len(missing),
                       primary_omitted_from_combined=0,
                       supplemental_distinct_opens=len(additions),
                       supplemental_with_conditional_endpoint=sum(a["has_conditional_terminal"] for a in additions),
                       supplemental_exposed_only=sum(not a["has_conditional_terminal"] for a in additions),
                       combined_distinct_opens=len(po)+len(additions),
                       primary_circular_payloads_preserved=True,
                       primary_open_payloads_and_order_preserved=True),
        open_search_accounting=dict(
            primary_limits=deepcopy(limits),conditional_limits=deepcopy(extra["limits"]),
            primary_status=ps["status"],conditional_status=es["status"],
            primary_expansions=ps["expansions"],conditional_expansions=es["expansions"],
            recorded_open_expansions_total=ps["expansions"]+es["expansions"],
            sum_of_independent_open_candidate_caps=2*limits["max_candidates"],
            sum_of_independent_open_expansion_caps=2*limits["max_expansions"],
            scope="Two independent budgets, not one enlarged or globally ranked search. Counts omit circular enumeration, chain comparison and replay-verification overhead. No new combined completeness claim.")
    )


def replay_supplemental_terminals(baseline_raw, bounded_raw, conditional_raw, *, confirmed=False):
    """Verify byte provenance and exact old reports before packaging their union.

    Inputs are the original JSON bytes, not BAM or truth. This deliberately
    replays the frozen searches for verification; it does not search for any
    additional candidates beyond the archived conditional report.
    """
    if confirmed is not True:
        raise ValueError("Explicitly opt into experimental supplemental reporting.")
    digests = {name:hashlib.sha256(raw).hexdigest() for name,raw in (
        ("baseline",baseline_raw),("bounded",bounded_raw),("conditional",conditional_raw))}
    baseline,bounded,conditional = map(json.loads,(baseline_raw,bounded_raw,conditional_raw))
    if (bounded["input_coherent_sha256"] != digests["baseline"] or
        conditional["input_baseline_sha256"] != digests["baseline"] or
        conditional["input_bounded_sha256"] != digests["bounded"]):
        raise ValueError("Input report byte provenance mismatch.")
    replay = replay_conditional_terminals(baseline,bounded,confirmed=True)
    replay.update(input_baseline_sha256=digests["baseline"],input_bounded_sha256=digests["bounded"])
    if replay != conditional:
        raise ValueError("Frozen conditional report mismatch.")
    result = _assemble(bounded,conditional)
    result["input_report_sha256"] = digests
    result["frozen_reports_replayed"] = "PASS"
    return result
