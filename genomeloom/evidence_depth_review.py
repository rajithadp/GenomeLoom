"""Opt-in, non-destructive chain/depth review of verified emitted candidates.

The policies were selected after RCV1 development scoring. They are descriptive,
not calibrated probabilities, independent validation or physical topology calls.
"""
from __future__ import annotations

from collections import Counter, defaultdict
import hashlib
import json
import math

from genomeloom.local_profile_fit import _depth_inventory, primitive_profile
from genomeloom.reconstruction_engine import validate_graph
from genomeloom.supplemental_terminals import replay_supplemental_terminals

METHOD = "GenomeLoom experimental evidence and depth review v1"
MIN_SEGMENT_BP = 10_000
TIE_ATOL = 1e-12
ZERO = "zero_background_relative_squared_residual"
BACKGROUND = "background_aware_relative_squared_residual"
POLICIES = {
    "chain_only": (True, None),
    "existing_criteria": (True, None),
    "depth_zero": (False, ZERO),
    "depth_background": (False, BACKGROUND),
    "chain_then_depth_zero": (True, ZERO),
    "chain_then_depth_background": (True, BACKGROUND),
}
SCOPE = (
    "Separate circular and open review of the union of two independently bounded "
    "searches. All original payloads and source ranks are preserved. Chain count "
    "is a compatibility count, not independent read support. Length-weighted "
    "single-profile depth loss is conditional on uniform sampling and one predominant "
    "architecture; zero background is a simplifying comparison, not a biological "
    "claim. The optional nonnegative intercept is not calibrated background. "
    "Unused eligible segments enter the loss. Proportional profiles cannot be "
    "distinguished by depth. No graph changes, filtering, combined search completeness, "
    "physical localisation, absolute copy number, mixture or confidence inference."
)


def fit_profile(profile, depths, lengths):
    """Frozen development arithmetic, including nonnegative boundary solutions."""
    x, y = tuple(profile), tuple(depths)
    if (len(x) != len(y) or len(x) != len(lengths)
            or any(type(v) is not int or v < 0 for v in x)
            or any(type(v) not in (int, float) or not math.isfinite(v) or v < 0 for v in y)
            or any(type(v) is not int or v <= 0 for v in lengths)):
        raise ValueError("Invalid aligned depth observations or multiplicities.")
    if not x or max(y, default=0) == 0:
        return dict(status="No_eligible_positive_depth")
    if not any(x):
        return dict(status="No_assessed_candidate_segments")
    total = sum(lengths)
    w = [v / total for v in lengths]
    maximum = max(y)
    z = [v / maximum for v in y]
    mean_x = math.fsum(a*b for a, b in zip(w, x))
    mean_z = math.fsum(a*b for a, b in zip(w, z))
    denominator = math.fsum(a*b*b for a, b in zip(w, z))

    def loss(background, amplification):
        return math.fsum(weight*(depth-background-amplification*m)**2
                         for weight, depth, m in zip(w, z, x))

    xx = math.fsum(a*b*b for a, b in zip(w, x))
    xy = math.fsum(a*b*c for a, b, c in zip(w, x, z))
    scale_zero = xy / xx
    zero_loss = loss(0, scale_zero)
    constant_loss = loss(mean_z, 0)
    result = {
        "zero_background_scale": scale_zero*maximum,
        ZERO: zero_loss/denominator,
        "constant_depth_relative_squared_residual": constant_loss/denominator,
    }
    if len(set(x)) == 1:
        result.update(status="Constant_multiplicity_unidentifiable", background_depth=None,
                      amplification_scale=None)
        result[BACKGROUND] = constant_loss/denominator
        return result
    variance = math.fsum(weight*(m-mean_x)**2 for weight, m in zip(w, x))
    covariance = math.fsum(weight*(m-mean_x)*(depth-mean_z)
                           for weight, m, depth in zip(w, x, z))
    slope = covariance/variance
    intercept = mean_z-slope*mean_x
    options = [(zero_loss, 0.0, scale_zero), (constant_loss, mean_z, 0.0)]
    if slope >= 0 and intercept >= 0:
        options.append((loss(intercept, slope), intercept, slope))
    best_loss, background, amplification = min(options, key=lambda a: a[0])
    if best_loss > min(zero_loss, constant_loss) + TIE_ATOL:
        raise ValueError("Nonnegative fitting boundary invariant failed.")
    result.update(status=("Fitted_positive_amplification" if amplification > TIE_ATOL
                          else "No_positive_amplification_in_fit"),
                  background_depth=background*maximum, amplification_scale=amplification*maximum,
                  residual_improvement=max(0.0, zero_loss-best_loss)/denominator)
    result[BACKGROUND] = best_loss/denominator
    return result


def _blocks(rows, policy):
    """Rank intervals, not a total order. IDs only control display inside ties."""
    chain_first, depth_field = POLICIES[policy]
    if not rows:
        return dict(status="No_emitted_candidates", groups=[])
    if chain_first and any(r["matched_chains"] is None for r in rows):
        return dict(status="Not_assessed_incomplete_chain_comparison", groups=[])
    if depth_field and any(depth_field not in r["depth_fit"] for r in rows):
        return dict(status="Not_assessed_incomplete_depth_comparison", groups=[])
    scores = []
    for r in rows:
        priority = (-r["matched_chains"],) if chain_first else ()
        if policy == "existing_criteria":
            priority += (r["reference_runs"], r["fragment_occurrences"])
        residual = r["depth_fit"][depth_field] if depth_field else 0.0
        scores.append((priority, residual, r["candidate_id"]))
    # Python's stable sort leaves incidental input order inside exact ties;
    # only the final displayed member IDs are sorted, not ranked.
    scores.sort(key=lambda t: (t[0], t[1]))
    groups = []
    for priority, residual, cid in scores:
        if (not groups or tuple(groups[-1]["priority"]) != priority
                or residual-groups[-1]["residual_anchor"] > TIE_ATOL):
            groups.append(dict(priority=list(priority), residual_anchor=residual, candidate_ids=[]))
        groups[-1]["candidate_ids"].append(cid)
    preceding = 0
    for n, group in enumerate(groups, 1):
        group["candidate_ids"].sort()
        size = len(group["candidate_ids"])
        group.update(group_rank=n, first_position=preceding+1, last_position=preceding+size)
        preceding += size
        if not depth_field:
            group["residual_anchor"] = None
    if preceding != len(rows):
        raise ValueError("Review ranking lost candidates.")
    return dict(status="Grouped_emitted_candidates", groups=groups)


def _evidence_groups(sample, topology, rows):
    strata = defaultdict(lambda: defaultdict(list))
    for r in rows:
        if r["matched_chain_ids"] is not None:
            strata[tuple(r["variant_junction_ids"])][tuple(r["matched_chain_ids"])].append(r["candidate_id"])
    out = []
    for variants, signatures in sorted(strata.items()):
        ids = {signature: "GL-evidence-"+hashlib.sha256(json.dumps(
            [sample, topology, variants, signature], separators=(",", ":")).encode()).hexdigest()[:24]
               for signature in signatures}
        for signature, members in sorted(signatures.items()):
            broader = sorted(ids[s] for s in signatures if frozenset(s) > frozenset(signature))
            out.append(dict(group_id=ids[signature], variant_junction_ids=list(variants),
                            matched_chain_ids=list(signature), candidate_ids=sorted(members),
                            status=("Broader_chain_signature_available" if broader else "Maximal_within_variant_set"),
                            broader_signature_groups=broader))
    return out


def _review(source):
    """Internal collector; caller has replayed and verified all frozen reports."""
    primary = source["primary"]
    ev, report = primary["evidence"], primary["report"]
    graph = ev["graph"]
    segments, junctions, _, chains = validate_graph(graph)
    obs = _depth_inventory(ev, segments)
    eligible = sorted((r for r in obs if r["length_bp"] >= MIN_SEGMENT_BP),
                      key=lambda r: r["segment_id"])
    eligible_ids = [r["segment_id"] for r in eligible]
    lengths = [r["length_bp"] for r in eligible]
    depths = [r["mean_matched_alignment_depth"] for r in eligible]
    cache = {}
    result = {}
    for topology in ("circular", "open"):
        members = [(c, "primary", rank) for rank, c in enumerate(report[topology+"_candidates"], 1)]
        if topology == "open":
            members += [(a["candidate"], "supplemental", a["conditional_report_rank"])
                        for a in source["supplemental"]["additions"]]
        if len({c["id"] for c, _, _ in members}) != len(members):
            raise ValueError("Duplicate candidate ID in topology review.")
        rows = []
        for c, pool, rank in members:
            m = Counter(f["segment_id"] for f in c["fragments"])
            j = Counter(f["outgoing_junction"] for f in c["fragments"] if f["outgoing_junction"] is not None)
            if (dict(m) != c["segment_multiplicities"] or set(m)-set(segments)
                    or dict(j) != c["junction_multiplicities"] or set(j)-set(junctions)):
                raise ValueError("Candidate multiplicity inventory differs.")
            if sum(segments[s].length*n for s, n in m.items()) != c["traversal_length_bp"]:
                raise ValueError("Candidate traversal length differs.")
            variants = sorted(k for k in j if junctions[k].kind == "variant")
            if not variants:
                raise ValueError("No variant junction in emitted architecture.")
            compat = c["chain_compatibility"]
            matched = compat["matched_chain_ids"]
            count = compat["n_matched_chains"]
            if matched is None:
                if count is not None or compat["status"] == "Compared_explored_candidates":
                    raise ValueError("Inconsistent missing chain comparison.")
            elif (compat["status"] != "Compared_explored_candidates" or count != len(matched)
                  or len(set(matched)) != count or set(matched)-set(chains)):
                raise ValueError("Invalid matched chain inventory.")
            raw = tuple(m[sid] for sid in eligible_ids)
            profile, divisor = primitive_profile(raw)
            if profile is None:
                profile = raw
            if profile not in cache:
                cache[profile] = fit_profile(profile, depths, lengths)
            rows.append(dict(candidate_id=c["id"], pool=pool, source_report_rank=rank,
                             reference_runs=c["reference_run_occurrences"],
                             fragment_occurrences=c["fragment_occurrences"],
                             variant_junction_ids=variants, matched_chains=count,
                             matched_chain_ids=None if matched is None else sorted(matched),
                             chain_comparison_status=compat["status"],
                             primitive_multiplicity_profile=list(profile), multiplicity_divisor=divisor,
                             depth_fit=dict(cache[profile])))
        result[topology] = dict(n_candidates=len(rows), candidates=rows,
                                evidence_groups=_evidence_groups(graph["sample"], topology, rows),
                                policies={policy: _blocks(rows, policy) for policy in POLICIES})
    return dict(schema_version=1, method=METHOD, scope=SCOPE,
                validation_status="Posthoc_RCV1_development_not_independently_validated",
                sample=graph["sample"], assembly=graph["assembly"], graph_sha256=report["graph_sha256"],
                input_report_sha256=source["input_report_sha256"], source_inventory=source["inventory"],
                source_search_accounting=source["open_search_accounting"],
                primary_circular_search_status=report["circular_search"]["status"],
                settings=dict(min_segment_bp=MIN_SEGMENT_BP, tie_absolute_tolerance=TIE_ATOL,
                              proposed_policy="chain_then_depth_zero",
                              comparison_policy="existing_criteria", sensitivity_policy="chain_then_depth_background",
                              missing_evidence="Abstain from a policy for the whole topology if a required score is missing"),
                observations=eligible, review=result, original_candidates_removed=0,
                graph_modified=False, source_rankings_modified=False, physical_localisation="Not_assessed",
                evaluation_truth_accessed=False)


def replay_evidence_depth_review(baseline_raw, bounded_raw, conditional_raw, *, confirmed=False):
    """Replay archived searches, then annotate their union without any truth input."""
    if confirmed is not True:
        raise ValueError("Explicitly opt into experimental evidence and depth review.")
    source = replay_supplemental_terminals(baseline_raw, bounded_raw, conditional_raw, confirmed=True)
    return _review(source)
