"""Opt-in development protocol; no changes to production discovery defaults.

The 3x/100 kb choice and review policy were developed on GL-EVAL-v2, not
independently validated. This module operates on complete depth inventories and
one already replayed graph at a time; it never consults simulated truth.
"""
from __future__ import annotations

from copy import deepcopy

from genomeloom import automatic_discovery as ad
from genomeloom.architecture_identifiability import circular_aliases
from genomeloom.local_profile_fit import fit_local_profiles

METHOD = "GenomeLoom experimental discovery and ambiguity-aware review v1"
DEPTH_FOLD = 3.0
MIN_SEED_BP = 100_000
PORT_TOLERANCE_BP = 20
PRIMARY_INDEL_BUDGET_BP = 0
MIN_FIT_SEGMENT_BP = 10_000
SCOPE = (
    "Post-hoc development protocol: alternative 100 kb coarse depth seeding, "
    "unchanged primary-depth floor, filters, padding and region budgets. "
    "Rank local single-profile fits within each graph with ties and unassessed candidates retained; "
    "recursively retain demonstrated component alternatives only if the reported "
    "chain-compatibility sets agree. No cross-graph closure, mixture abundance, "
    "physical localisation or calibrated confidence. All generated candidates remain available. "
    "Candidate availability on the development panel does not establish independent accuracy."
)


def policy():
    return dict(relative_threshold=DEPTH_FOLD, min_region_bp=MIN_SEED_BP,
                port_tolerance_bp=PORT_TOLERANCE_BP,
                primary_indel_budget_bp=PRIMARY_INDEL_BUDGET_BP,
                min_fit_segment_bp=MIN_FIT_SEGMENT_BP)


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def replan_discovery(saved, *, confirmed=False):
    """Replay the original complete depth inventory before applying a new policy.

    Source metadata is preserved, not certified against a BAM here. A live
    caller must independently verify the source snapshot before using the plan.
    The input dictionary and production constants are never mutated.
    """
    _check(confirmed is True, "Explicitly opt into the experimental protocol.")
    lengths = saved["autosome_lengths"]
    rows = saved["depth_windows"]
    _check(isinstance(rows, list) and len(rows) <= ad.MAX_WINDOWS,
           "Invalid depth inventory size.")
    _check(all(isinstance(r, (tuple, list)) and len(r) == 4 and
               isinstance(r[0], str) and all(type(v) is int for v in r[1:]) for r in rows),
           "Invalid depth inventory row.")
    text = "".join("\t".join(map(str, r)) + "\n" for r in rows)
    original = ad.discovery_from_depths(text, lengths)
    # The depth inventory does not include discarded legacy progress lines.
    skipped = saved.get("legacy_progress_lines")
    _check(type(skipped) is int and 0 <= skipped <= len(lengths), "Invalid legacy progress count.")
    _check(all(saved.get(k) == v for k, v in original.items() if k != "legacy_progress_lines"),
           "Saved original discovery does not replay exactly.")
    median, threshold, seeds = ad.rank_regions(original["depth_windows"],
        relative_threshold=DEPTH_FOLD, min_region_bp=MIN_SEED_BP)
    out = deepcopy(saved)
    out.update(method=METHOD, scope=SCOPE, experimental_policy=policy(),
               median_primary_depth=median, threshold=threshold, discovered_regions=seeds,
               plan=ad.select_regions(seeds, lengths))
    out["settings"].update(relative_threshold=DEPTH_FOLD, min_region_bp=MIN_SEED_BP)
    return out


def review_circular_candidates(evidence, report, *, confirmed=False):
    """Keep rank-1/unassessed IDs plus same-chain component witnesses.

    The report must be independently replayed by the caller. The two existing
    algorithms verify graph identity and candidate multiplicities. Apply only
    directed, demonstrated component relationships in this graph; no truth or
    cross-scenario transfer. Work-limited alias inventories remain explicit.
    """
    _check(confirmed is True, "Explicitly opt into the experimental protocol.")
    fit = fit_local_profiles(evidence, report, min_segment_bp=MIN_FIT_SEGMENT_BP, confirmed=True)
    audit = circular_aliases(evidence, report)
    candidates = {c["id"] for c in report["circular_candidates"]}
    rows = fit["circular"]["candidates"]
    _check({r["candidate_id"] for r in rows} == candidates, "Fit candidate inventory differs.")
    rank1 = {r["candidate_id"] for r in rows if r["rank"] == 1}
    unassessed = {r["candidate_id"] for r in rows if r["rank"] is None}
    original = rank1 | unassessed
    retained = set(original)
    changed = True
    while changed:
        changed = False
        for rel in audit["relations"]:
            if (rel["chain_status"] != "Same_reported_chain_compatibility_union"
                    or rel["target_id"] not in retained):
                continue
            components = {p["candidate_id"] for p in rel["components"]}
            _check(components <= candidates, "Alias component is outside the emitted inventory.")
            additions = components - retained
            if additions:
                retained.update(additions)
                changed = True
    _check(original <= retained <= candidates, "Invalid review inventory.")
    witnesses = [r for r in audit["relations"]
                 if r["target_id"] in retained and
                 r["chain_status"] == "Same_reported_chain_compatibility_union"]
    return dict(method=METHOD, scope=SCOPE, policy=policy(), graph_sha256=report["graph_sha256"],
                circular_search_status=report["circular_search"]["status"],
                alias_audit_status=audit["status"], all_candidate_ids=sorted(candidates),
                rank1_ids=sorted(rank1), unassessed_ids=sorted(unassessed),
                original_review_ids=sorted(original), ambiguity_aware_ids=sorted(retained),
                added_ids=sorted(retained-original), retained_alias_witnesses=witnesses,
                fit=fit, alias_audit=audit, physical_localisation="Not_assessed")
