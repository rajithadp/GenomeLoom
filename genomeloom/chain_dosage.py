"""Ordered-chain-aware conditional depth allocation within explored architectures."""
from __future__ import annotations

from collections import defaultdict
import time

import numpy as np

from genomeloom.joint_dosage import _matrix, _require, _finite, _solve, TOL
from genomeloom.relative_dosage import _digest
from genomeloom.topology_competition import compare_topologies

METHOD = "GenomeLoom ordered-chain compatible depth allocation v0.1"
MAX_RANGE_GROUPS = 150
MAX_CHAIN_PROFILES = 150
TIME_BUDGET_SECONDS = 60
SMALL_CEILING = 1e-6 # in units of maximum assessed relative depth
SCOPE = (
    "Conditional allocation over explored circular and open candidates. Retain the declared "
    "fraction of maximum length-weighted allocated primary-depth signal. For each assessed "
    "ordered chain, maximize the sum of coefficients of compatible candidates under depth "
    "constraints alone to obtain its standalone compatible mass ceiling. Then maximize "
    "the minimum fraction of those positive ceilings jointly attainable at the depth floor. "
    "Candidate ranges condition on the declared fraction of this common score. A candidate "
    "contributes once to each compatible chain, regardless of embedding count; the same "
    "coefficient may be compatible with several chains. Distinct read-key counts are "
    "descriptive only, not converted to abundance, probabilities, junction CN or independent "
    "read likelihoods. Unmatched, unresolved, zero-capacity and unassessed chains are "
    "retained but do not enter the max-min objective. Identical assessed depth AND chain "
    "profiles are pooled, not arbitrarily split. These are numerical feasible-set ranges "
    "under a chosen modeling objective, not biological evidence of presence/absence, "
    "physical circularity, absolute CN, confidence intervals or ranking of callers."
)


def _inputs(report, dosage):
    assessed, candidates, A = _matrix(dosage)
    topo = compare_topologies(report)
    graph = report["source_graph"]
    _require(dosage["graph_sha256"] == topo["graph_sha256"] and
             dosage["sample"] == graph["sample"] and dosage["assembly"] == graph["assembly"] and
             dosage["circular_search"] == topo["circular_search"] and
             dosage["open_search"] == topo["open_search"], "Dosage and graph/search provenance differs.")
    ev = report["bam_evidence"]
    _require(all(dosage["source"][k] == ev["source"][k]
                 for k in ("input_stamps", "bam_header_sha256")),
             "Dosage and graph BAM source differs.")
    geometry = {s["id"]: (s["chrom"], s["start0"], s["end0"]) for s in graph["segments"]}
    _require({s["segment_id"]: (s["chrom"], s["start0"], s["end0"]) for s in dosage["segment_depth"]} == geometry,
             "Dosage segment inventory differs from graph.")
    paths = {p["id"]: ("Circular", p) for p in report["candidates"]}
    paths.update({p["id"]: ("Open", p) for p in topo["open_candidates"]})
    _require(set(paths) == {c["candidate_id"] for c in candidates}, "Dosage candidate inventory differs from graph.")
    for c in candidates:
        kind, p = paths[c["candidate_id"]]
        _require(kind == c["topology"] and
                 {r["segment_id"]: r["occurrences"] for r in c["assessed_segments"]+c["unassessed_segments"]}
                 == p["segment_multiplicities"] and c["traversal_length_bp"] == p["traversal_length_bp"],
                 "Dosage candidate multiplicities differ from graph.")
    chains = {c["id"]: c for c in graph.get("chains", [])}
    rows = ev.get("chain_evidence", [])
    evidence = {c["chain_id"]: c for c in rows}
    _require(len(evidence) == len(rows) and set(evidence) == set(chains),
             "BAM ordered-chain evidence inventory differs from graph.")
    for cid, c in chains.items():
        row = evidence[cid]
        _require(row["segments"] == c["segments"] and row["junctions"] == c["junctions"] and
                 row["n_transitions"] == len(c["junctions"]) and
                 type(row["n_distinct_read_keys"]) is int and row["n_distinct_read_keys"] > 0,
                 "Ordered-chain evidence geometry or count differs.")
    comparison = topo["chain_comparison"]
    assignments = comparison["assignments"]
    _require({a["chain_id"] for a in assignments} == set(chains) and len(assignments) == len(chains),
             "Ordered-chain compatibility inventory differs.")
    match_rows = []
    for a in assignments:
        row = dict(evidence[a["chain_id"]], compatibility_status=a["status"],
                   circular_ids=a["circular_ids"], open_ids=a["open_ids"])
        if comparison["status"] == "Compared_explored_candidates":
            for kind, ids in (("Circular", row["circular_ids"]), ("Open", row["open_ids"])):
                _require(ids is not None and len(ids) == len(set(ids)) and
                         all(cid in paths and paths[cid][0] == kind for cid in ids),
                         "Invalid chain-to-candidate assignments.")
        match_rows.append(row)
    return assessed, candidates, A, match_rows, comparison["status"]


def _allocate(assessed, candidates, A, chain_rows, comparison_status, depth_fraction, chain_fraction):
    """Pure conditional LP core. Match rows are already verified against graph replay."""
    _require(_finite(depth_fraction) and 0.9 <= depth_fraction <= 1 and
             _finite(chain_fraction) and 0.9 <= chain_fraction <= 1,
             "Depth and chain optimum fractions must be 0.90–1.00.")
    deadline = time.monotonic() + TIME_BUDGET_SECONDS
    depth = np.array([s["relative_depth"] for s in assessed], dtype=float)
    lengths = np.array([s["length_bp"] for s in assessed], dtype=float)
    weights = lengths/lengths.sum() if len(lengths) else lengths
    scale = float(depth.max(initial=0)) or 1.
    b = depth/scale
    total_mass = float(lengths@depth)
    known = comparison_status == "Compared_explored_candidates"
    # All available chain assignments, including those without assessed candidates.
    matched = [set(r["circular_ids"]+r["open_ids"]) if known else set() for r in chain_rows]
    groups = defaultdict(list)
    unassessed = set()
    for j,c in enumerate(candidates):
        column = tuple(int(v) for v in A[:,j])
        if not any(column):
            unassessed.add(c["candidate_id"])
            continue
        signature = tuple(int(c["candidate_id"] in m) for m in matched)
        groups[column,signature].append(c)
    keys = list(groups)
    n = len(keys)
    M = np.array([v for v,h in keys], dtype=float).T if n else np.zeros((len(depth),0))
    H = np.array([h for v,h in keys], dtype=float).T if n else np.zeros((len(chain_rows),0))
    objective = M.T@weights
    if n and total_mass:
        _, neg, gap = _solve(-objective,M,b,deadline)
        maximum = max(0.,-neg)
    else:
        maximum, gap = 0., 0.
    depth_B = np.vstack([M,-objective])
    depth_b = np.r_[b,-depth_fraction*maximum]
    positive = {}
    chain_results = []
    profiles = {tuple(h) for h in H if np.any(h)}
    _require(len(profiles)<=MAX_CHAIN_PROFILES, "Too many distinct chain profiles for the bounded joint solver.")
    ceilings = {}
    for i,(r,h,m) in enumerate(zip(chain_rows,H,matched)):
        out = dict(r, n_matching_assessed_candidates=len(m-unassessed) if known else None,
                   n_matching_unassessed_candidates=len(m&unassessed) if known else None,
                   standalone_compatible_ceiling=None, depth_only_minimum=None, depth_only_maximum=None,
                   chain_conditional_minimum=None, chain_conditional_maximum=None,
                   example_compatible_mass=None, fraction_of_standalone_ceiling=None)
        if not known:
            status = "Not_assessed_compatibility_work_limit"
        elif not m:
            status = "No_matching_explored_candidate"
        elif not np.any(h):
            status = "No_matching_assessed_candidate"
        else:
            profile = tuple(h)
            if profile not in ceilings:
                if total_mass:
                    _, neg, g = _solve(-h,M,b,deadline)
                    gap = max(gap,g)
                    ceiling = max(0.,-neg)
                else:
                    ceiling = 0.
                ceilings[profile] = ceiling
            ceiling = ceilings[profile]
            out["standalone_compatible_ceiling"] = ceiling*scale
            if ceiling <= SMALL_CEILING:
                status = "Zero_or_numerically_small_ceiling"
            else:
                status = "Included"
                positive[i] = ceiling
        out["status"] = status
        chain_results.append(out)
    result = dict(status="No_positive_capacity_chain" if known else "No_supplied_chains" if not chain_rows
                  else "Compatibility_not_assessed",
                  n_assessed_segments=len(assessed), n_assessed_candidates=sum(map(len,groups.values())),
                  n_candidates=len(candidates), n_unassessed_candidates=len(unassessed),
                  unassessed_candidate_ids=sorted(unassessed), assessed_segment_ids=[r["segment_id"] for r in assessed],
                  relative_depth_scale=scale,
                  n_distinct_depth_chain_profiles=n, n_objective_chains=len(positive),
                  n_multi_transition_chains=sum(r["n_transitions"]>1 for r in chain_rows),
                  n_multi_transition_objective_chains=sum(chain_rows[i]["n_transitions"]>1 for i in positive),
                  numerical_matrix_rank=int(np.linalg.matrix_rank(np.vstack([M,H]))) if n else 0,
                  total_assessed_relative_bp_mass=total_mass,
                  maximum_depth_allocated_fraction=maximum*scale*float(lengths.sum())/total_mass if total_mass else None,
                  minimum_depth_allocated_relative_bp_mass=depth_fraction*maximum*scale*float(lengths.sum()),
                  maximum_common_ceiling_fraction=None, minimum_common_ceiling_fraction=None,
                  example_allocated_fraction=None, example_group_allocation=[], example_segment_allocation=[],
                  group_ranges=[], candidate_ranges=[], range_status="No_chain_objective", chains=chain_results,
                  maximum_solver_primal_dual_gap_normalized=gap)
    if not positive:
        result["candidate_ranges"]=[dict(candidate_id=c["candidate_id"],topology=c["topology"],
            assessment_status=c["capacity_status"],group_id=None,minimum=None,maximum=None,
            range_status="Not_assessed" if c["candidate_id"] in unassessed else "No_chain_objective") for c in candidates]
        return result
    # Maximize t with 0<=t<=1 and H_i x/u_i >= t for every positive-capacity
    # chain. Rows with equal signatures can share the ceiling, not evidence counts.
    P = np.vstack([H[i]/u for i,u in positive.items()])
    B = np.vstack([np.column_stack([depth_B,np.zeros(len(depth_b))]),
                   np.column_stack([-P,np.ones(len(P))]), np.r_[np.zeros(n),1.]])
    rhs = np.r_[depth_b,np.zeros(len(P)),1.]
    x,_,g = _solve(np.r_[np.zeros(n),-1.],B,rhs,deadline)
    gap = max(gap,g)
    score = min(1.,max(0.,float(x[-1])))
    floor = chain_fraction*score
    final_B = np.vstack([depth_B,-P])
    final_b = np.r_[depth_b,np.full(len(P),-floor)]
    witness = x[:-1]
    result.update(status="Optimized",maximum_common_ceiling_fraction=score,
                  minimum_common_ceiling_fraction=floor,
                  example_allocated_fraction=float(lengths@(M@witness*scale))/total_mass if total_mass else None,
                  range_status="Computed" if n<=MAX_RANGE_GROUPS else "Not_computed_group_budget")
    def bounds(h, constraints, rhs):
        nonlocal gap
        _, lo, g1 = _solve(h,constraints,rhs,deadline)
        _, hi, g2 = _solve(-h,constraints,rhs,deadline)
        gap = max(gap,g1,g2)
        _require(lo <= -hi + TOL, "Inconsistent chain-conditioned range.")
        return max(0.,lo*scale),max(0.,-hi*scale)
    range_cache = {}
    for i,r in enumerate(chain_results):
        if i not in positive:
            continue
        h = H[i]
        key = tuple(h)
        if key not in range_cache:
            range_cache[key] = (*bounds(h,depth_B,depth_b),*bounds(h,final_B,final_b))
        lo,hi,new_lo,new_hi = range_cache[key]
        example = float(h@witness*scale)
        r.update(depth_only_minimum=lo, depth_only_maximum=hi,
                 chain_conditional_minimum=new_lo,chain_conditional_maximum=new_hi,
                 example_compatible_mass=example,fraction_of_standalone_ceiling=example/r["standalone_compatible_ceiling"])
    for j,key in enumerate(keys):
        members=groups[key]
        group_id=f"CG{j+1}"
        result["example_group_allocation"].append(dict(
            group_id=group_id,candidate_ids=[c["candidate_id"] for c in members],
            coefficient_sum=float(witness[j]*scale),
            segment_multiplicities={s["segment_id"]:v for s,v in zip(assessed,key[0]) if v},
            matched_chain_ids=[r["chain_id"] for r,v in zip(chain_rows,key[1]) if v]))
        if n<=MAX_RANGE_GROUPS:
            e=np.zeros(n);e[j]=1
            lo,hi=bounds(e,final_B,final_b)
            result["group_ranges"].append(dict(group_id=group_id,minimum_sum=lo,maximum_sum=hi))
        else:
            lo=hi=None
        for c in members:
            result["candidate_ranges"].append(dict(candidate_id=c["candidate_id"],topology=c["topology"],
                assessment_status=c["capacity_status"],group_id=group_id,
                range_status=result["range_status"],minimum=(lo if len(members)==1 else 0.) if lo is not None else None,
                maximum=hi))
    for c in candidates:
        if c["candidate_id"] in unassessed:
            result["candidate_ranges"].append(dict(candidate_id=c["candidate_id"],topology=c["topology"],
                assessment_status=c["capacity_status"],group_id=None,range_status="Not_assessed",minimum=None,maximum=None))
    allocated=M@witness*scale
    result["example_segment_allocation"]=[dict(segment_id=s["segment_id"],observed_relative_depth=float(y),
        allocated_relative_depth=float(a),unallocated_relative_depth=float(y-a)) for s,y,a in zip(assessed,depth,allocated)]
    result["maximum_solver_primal_dual_gap_normalized"]=gap
    return result


def chain_aware_allocation(report, dosage, *, depth_fraction=0.99, chain_fraction=0.99):
    """Replay exact graph compatibility and solve a conditional shared-depth model."""
    import scipy
    assessed,candidates,A,rows,status=_inputs(report,dosage)
    model=_allocate(assessed,candidates,A,rows,status,depth_fraction,chain_fraction)
    return dict(schema_version=1,method=METHOD,scope=SCOPE,sample=dosage["sample"],assembly=dosage["assembly"],
                graph_sha256=dosage["graph_sha256"],source_dosage_sha256=_digest(dosage),
                source_report_sha256=_digest(report), chain_comparison_status=status,
                circular_search=dosage["circular_search"],open_search=dosage["open_search"],
                parameters=dict(depth_fraction=depth_fraction,chain_fraction=chain_fraction,
                    scipy_version=scipy.__version__,solver="scipy.optimize.linprog highs",
                    maximum_range_groups=MAX_RANGE_GROUPS,maximum_chain_profiles=MAX_CHAIN_PROFILES,
                    time_budget_seconds=TIME_BUDGET_SECONDS,normalized_small_ceiling=SMALL_CEILING,
                    normalized_certificate_tolerance=TOL),
                physical_localisation="Not_assessed",absolute_copy_number="Not_assessed",model=model)
