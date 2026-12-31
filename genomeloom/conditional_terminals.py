"""Opt-in post-hoc conditional terminal hypotheses on an unchanged bounded graph.

This policy was developed after RCV1 independent scoring and is not independently
validated. It supplies no new edges, truth coordinates, terminal trimming, copy
number fitting or physical topology calls.
"""
from __future__ import annotations

from genomeloom.reference_run_search import ReferenceRunLimits, reconstruct_reference_runs

METHOD = "GenomeLoom experimental conditional terminal hypotheses v1"


def _reference_edges(evidence):
    out = {}
    for j in evidence["junction_evidence"]:
        if j["kind"] != "reference":
            continue
        pair = tuple(sorted((tuple(j["boundary_a"]), tuple(j["boundary_b"]))))
        a, b = pair
        if a[:2] != b[:2] or {a[2], b[2]} != {"L", "R"} or pair in out:
            raise ValueError("Invalid or duplicated reference boundary evidence.")
        out[pair] = j
    return out


def _ports(report):
    out = {}
    for p in report["exposed_ports"]:
        key = (p["segment"], p["side"])
        if key in out:
            raise ValueError("Duplicated exposed port.")
        out[key] = (p["chrom"], p["position0"], p["side"])
    return out


def conditional_ports(baseline, bounded):
    """Derive endpoints without truth: old exposed ports consumed by new bounded edges.

    Reports must be from the same segmentation, with unchanged variants and no
    removed reference boundary. The caller verifies the frozen search reports.
    """
    old, new = baseline["evidence"], bounded["evidence"]
    if old["graph"]["segments"] != new["graph"]["segments"]:
        raise ValueError("Segment geometry changed.")
    if old["segment_depth"] != new["segment_depth"] or old["regions"] != new["regions"]:
        raise ValueError("Matched depth or discovery regions changed.")
    if any(old["graph"][k] != new["graph"][k] for k in ("sample", "assembly", "coordinate_system")):
        raise ValueError("Graph source changed.")
    def variants(e):
        return [j for j in e["junction_evidence"] if j["kind"] == "variant"]
    if variants(old) != variants(new):
        raise ValueError("Variant evidence changed.")
    old_refs, new_refs = _reference_edges(old), _reference_edges(new)
    if not old_refs.keys() <= new_refs.keys():
        raise ValueError("Original reference boundaries removed.")
    added = sorted(new_refs.keys() - old_refs.keys())
    added_endpoints = set()
    for edge in added:
        j = new_refs[edge]
        if (j["n_contiguous_read_keys"] != 0 or j["n_bounded_only_read_keys"] <= 0 or
                j["n_bounded_only_read_keys"] != j["n_distinct_read_keys"]):
            raise ValueError("New reference boundary not supported exclusively by bounded-only keys.")
        added_endpoints.update(edge)
    old_ports, new_ports = _ports(baseline["report"]), _ports(bounded["report"])
    if not new_ports.keys() <= old_ports.keys() or any(old_ports[k] != p for k,p in new_ports.items()):
        raise ValueError("Unexpected increase/change in exposed ports.")
    consumed = sorted(old_ports.keys() - new_ports.keys())
    if any(old_ports[k] not in added_endpoints for k in consumed):
        raise ValueError("Previously exposed port consumed without new bounded boundary evidence.")
    return dict(ports=[list(p) for p in consumed],
                lost_exposure=[dict(segment=k[0], side=k[1], chrom=old_ports[k][0],
                                    position0=old_ports[k][1]) for k in consumed],
                newly_added_reference_boundaries=[[list(a),list(b)] for a,b in added])


def replay_conditional_terminals(baseline, bounded, *, confirmed=False):
    """Replay both frozen reports, then change only open endpoint eligibility."""
    if confirmed is not True:
        raise ValueError("Explicitly opt into experimental conditional terminal hypotheses.")
    before, after = baseline["report"], bounded["report"]
    if bounded["baseline_graph_sha256"] != before["graph_sha256"]:
        raise ValueError("Bounded report does not refer to this baseline graph.")
    if before["limits"] != after["limits"]:
        raise ValueError("Search bounds changed.")
    limits = ReferenceRunLimits(**before["limits"])
    for name, saved in (("baseline", baseline), ("bounded", bounded)):
        evidence = saved["evidence"]
        replayed = reconstruct_reference_runs(evidence["graph"], limits, regions=evidence["regions"])
        if replayed != saved["report"]:
            raise ValueError(f"Frozen {name} search report mismatch.")
    derived = conditional_ports(baseline, bounded)
    evidence = bounded["evidence"]
    report = reconstruct_reference_runs(evidence["graph"], limits, regions=evidence["regions"],
                                        conditional_terminal_ports=derived["ports"])
    if (report["graph_sha256"] != after["graph_sha256"] or report["source_graph"] != after["source_graph"] or
            report["limits"] != after["limits"] or report["circular_search"] != after["circular_search"] or
            report["exposed_ports"] != after["exposed_ports"]):
        raise ValueError("Conditional endpoint policy changed graph, limits or circular search.")
    def tokens(r):
        return {c["id"]: c["canonical_tokens"] for c in r["circular_candidates"]}
    if tokens(report) != tokens(after):
        raise ValueError("Circular candidate inventory changed.")
    orig_ids = {c["id"] for c in after["open_candidates"]}
    new_ids = {c["id"] for c in report["open_candidates"]}
    complete = "Complete_within_declared_bounds"
    if (after["open_search"]["status"] == report["open_search"]["status"] == complete
            and not orig_ids <= new_ids):
        raise ValueError("Complete conditional search lost an original open walk.")
    return dict(schema_version=1, method=METHOD,
                validation_status="Posthoc_RCV1_development_not_independently_validated",
                scope="Unchanged bounded reference graph; opt-in old exposed endpoints consumed by new bounded-only reference connections. Conditional endpoints are hypotheses, not confirmed termini.",
                frozen_baseline_and_bounded_replay="PASS", policy=derived,
                bounded_graph_sha256=after["graph_sha256"],
                comparison=dict(original_circles=after["n_circular_candidates"],
                    conditional_circles=report["n_circular_candidates"],
                    original_opens=after["n_open_candidates"], conditional_opens=report["n_open_candidates"],
                    original_open_search=after["open_search"]["status"],
                    conditional_open_search=report["open_search"]["status"],
                    retained_open_count=len(orig_ids & new_ids),
                    newly_emitted_open_count=len(new_ids - orig_ids),
                    not_emitted_original_open_count=len(orig_ids - new_ids),
                    circular_candidate_payloads_unchanged=after["circular_candidates"]==report["circular_candidates"]),
                evidence=evidence, report=report, physical_localisation="Not_assessed")
