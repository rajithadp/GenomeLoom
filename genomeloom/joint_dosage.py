"""Conditional joint allocation of matched primary-depth signal, not CN inference."""
from __future__ import annotations

import math
import time
from collections import defaultdict

import numpy as np

from genomeloom.relative_dosage import METHOD as DOSAGE_METHOD, _digest

METHOD = "GenomeLoom joint relative-depth allocation v0.1"
MAX_SEGMENTS = 200
MAX_CANDIDATES = 1000
MAX_RANGE_GROUPS = 150
TIME_BUDGET_SECONDS = 60
TOL = 1e-7
SCOPE = (
    "Nonnegative candidate coefficients in baseline-depth equivalents, subject to "
    "sum of occurrence-weighted coefficients <= measured relative depth on each assessed segment. "
    "Maximize length-weighted allocated signal with no assumed background; remaining signal is "
    "unallocated, not an estimate of chromosomal background. Circular-only, open-only and joint "
    "scenarios use the same assessed segment universe, including segments outside all candidates. "
    "Identical assessed multiplicity vectors are grouped; joint ranges condition on the declared "
    "fraction of the maximum allocated signal. These are numerical feasible-set ranges, not "
    "confidence intervals or estimates of molecule counts. Unassessed fragments and unexplored paths "
    "may alter results. No read-chain fitting, absolute CN, purity/ploidy calibration, "
    "bias correction, physical topology classification or ranking of biological likelihood."
)


def _require(ok, msg):
    if not ok:
        raise ValueError(msg)


def _finite(x):
    return type(x) in (int, float) and math.isfinite(x)


def _matrix(dosage):
    """Check the internal dosage inventory before constructing the measured matrix."""
    _require(dosage.get("schema_version") == 1 and dosage.get("method") == DOSAGE_METHOD,
             "Expected a GenomeLoom matched-filter relative dosage snapshot.")
    baseline = dosage["baseline_primary_depth"]
    _require(_finite(baseline) and baseline >= 0, "Invalid depth baseline.")
    rows, candidates = dosage["segment_depth"], dosage["candidate_dosage"]
    _require(len(rows) <= MAX_SEGMENTS and len(candidates) <= MAX_CANDIDATES,
             "Joint dosage input exceeds analysis budget.")
    by_id = {}
    allowed = {"Assessed", "Below_minimum_segment_length", "Outside_autosomal_baseline", "Zero_baseline"}
    for r in rows:
        sid = r["segment_id"]
        _require(isinstance(sid, str) and sid and sid not in by_id, "Invalid/duplicate segment ID.")
        n = r["length_bp"]
        _require(type(n) is int and n > 0 and n == r["end0"] - r["start0"],
                 "Invalid measured segment span.")
        _require(r["capacity_status"] in allowed, "Unknown segment assessment status.")
        ratio = r["relative_depth"]
        if ratio is not None:
            _require(_finite(ratio) and ratio >= 0 and baseline > 0
                     and math.isclose(ratio, r["mean_primary_depth"]/baseline, rel_tol=1e-12),
                     "Inconsistent relative segment depth.")
        if r["capacity_status"] == "Assessed":
            _require(ratio is not None, "Assessed segments require available relative depth.")
        by_id[sid] = r
    assessed = sorted((r for r in rows if r["capacity_status"] == "Assessed"),
                      key=lambda r: r["segment_id"])
    pos = {r["segment_id"]: i for i, r in enumerate(assessed)}
    A = np.zeros((len(assessed), len(candidates)), dtype=np.int64)
    seen = set()
    for j, c in enumerate(candidates):
        cid = c["candidate_id"]
        _require(isinstance(cid, str) and cid and cid not in seen and c["topology"] in ("Circular", "Open"),
                 "Invalid or duplicate candidate identity/topology.")
        seen.add(cid)
        used, missing = c["assessed_segments"], c["unassessed_segments"]
        _require(bool(used or missing), "Candidate has no fragment occurrence.")
        visited = set()
        for row, is_assessed in [(r, True) for r in used] + [(r, False) for r in missing]:
            sid, n = row["segment_id"], row["occurrences"]
            _require(sid in by_id and sid not in visited and type(n) is int and 1 <= n <= 32,
                     "Unknown/duplicate segment or invalid occurrence count.")
            visited.add(sid)
            _require((sid in pos) == is_assessed, "Candidate segment assessment disagrees with depth inventory.")
            if is_assessed:
                ratio = by_id[sid]["relative_depth"]
                _require(row["relative_depth"] == ratio and row["relative_depth_per_occurrence"] == ratio/n,
                         "Candidate dosage disagrees with measured relative depth.")
                A[pos[sid], j] = n
            else:
                _require(row["reason"] == by_id[sid]["capacity_status"], "Candidate missing-segment reason differs.")
        _require(sum(by_id[r["segment_id"]]["length_bp"] * r["occurrences"]
                     for r in used + missing) == c["traversal_length_bp"], "Candidate traversal length differs.")
        expected = "Not_assessed" if not used else "Partial" if missing else "All_segments_assessed"
        _require(c["capacity_status"] == expected, "Candidate assessment status differs.")
        ceiling = min((r["relative_depth_per_occurrence"] for r in used), default=None)
        _require(c["conditional_relative_ceiling"] == ceiling, "Candidate conditional ceiling differs.")
    return assessed, candidates, A


def _solve(c, B, b, deadline):
    """Solve a bounded LP and check a numerical primal/dual certificate."""
    from scipy.optimize import linprog

    remaining = deadline - time.monotonic()
    if remaining <= 0:
        raise RuntimeError("Joint dosage time budget exceeded; no partial allocation is emitted.")
    result = linprog(c, A_ub=B, b_ub=b, bounds=(0, None), method="highs",
                     options={"time_limit": remaining, "primal_feasibility_tolerance": 1e-9,
                              "dual_feasibility_tolerance": 1e-9})
    if not result.success:
        raise RuntimeError("Joint dosage LP did not reach an optimum: " + result.message)
    x = np.maximum(result.x, 0)
    y = result.ineqlin.marginals
    primal, dual = float(c @ x), float(b @ y)
    _require(np.all(np.isfinite(x)) and np.all(np.isfinite(y))
             and np.max(B @ x - b, initial=0) <= TOL
             and np.max(y, initial=0) <= TOL
             and np.max(B.T @ y - c, initial=0) <= TOL
             and abs(primal-dual) <= TOL * max(1, abs(primal), abs(dual)),
             "Joint dosage numerical certificate failed.")
    return x, primal, abs(primal-dual)


def joint_depth_allocation(dosage, *, optimal_fraction=0.99):
    """Compare conditional allocations and joint near-optimal coefficient ranges.

    Zero-measurement columns are not solved: no measured constraint bounds their
    coefficients. The returned report never interprets a zero allocation as absence.
    """
    _require(_finite(optimal_fraction) and 0.9 <= optimal_fraction <= 1,
             "Minimum fraction of optimum must be 0.90–1.00.")
    import scipy
    assessed, candidates, A = _matrix(dosage)
    depth = np.array([r["relative_depth"] for r in assessed], dtype=float)
    lengths = np.array([r["length_bp"] for r in assessed], dtype=float)
    scale = float(depth.max(initial=0)) or 1.0
    b = depth/scale
    w = lengths/lengths.sum() if len(lengths) else lengths
    total_mass = float(lengths @ depth)
    deadline = time.monotonic() + TIME_BUDGET_SECONDS
    scenarios = []
    ranges = []
    for mode in ("Circular", "Open", "Joint"):
        selected = [j for j, c in enumerate(candidates) if mode == "Joint" or c["topology"] == mode]
        groups = defaultdict(list)
        unassessed = []
        for j in selected:
            v = tuple(int(n) for n in A[:, j])
            if any(v):
                groups[v].append(j)
            else:
                unassessed.append(candidates[j]["candidate_id"])
        keys = list(groups)
        M = np.array(keys, dtype=float).T if keys else np.zeros((len(assessed), 0))
        c = M.T @ w
        gap = 0.0
        if keys and total_mass > 0:
            x, _, gap = _solve(-c, M, b, deadline)
        else:
            x = np.zeros(len(keys))
        optimum = float(c @ x)
        allocated = M @ x * scale
        rank = int(np.linalg.matrix_rank(M)) if M.size else 0
        scenario = dict(mode=mode, n_candidates=len(selected), n_assessed_candidates=sum(map(len, groups.values())),
                        n_unassessed_candidates=len(unassessed), unassessed_candidate_ids=unassessed,
                        n_distinct_assessed_profiles=len(keys),
                        n_active_assessed_segments=int(np.count_nonzero(np.any(M, axis=1))),
                        numerical_matrix_rank=rank,
                        n_candidate_columns_minus_rank=sum(map(len, groups.values())) - rank,
                        status="Allocated" if len(assessed) and total_mass > 0 and keys else
                            "No_assessed_candidates" if not keys else "No_positive_measured_signal",
                        maximum_allocated_relative_bp_mass=float(lengths @ allocated),
                        total_assessed_relative_bp_mass=total_mass,
                        maximum_allocated_fraction=float(lengths @ allocated)/total_mass if total_mass else None,
                        solver_primal_dual_gap_normalized=gap,
                        example_group_allocation=[
                            dict(group_id=f"G{i+1}", candidate_ids=[candidates[j]["candidate_id"] for j in groups[v]],
                                 coefficient_sum=float(x[i]*scale),
                                 segment_multiplicities={r["segment_id"]: n for r,n in zip(assessed,v) if n})
                            for i,v in enumerate(keys)],
                        example_segment_allocation=[
                            dict(segment_id=r["segment_id"], observed_relative_depth=float(y),
                                 allocated_relative_depth=float(a), unallocated_relative_depth=float(y-a))
                            for r,y,a in zip(assessed,depth,allocated)])
        if mode == "Joint":
            compute = len(keys) <= MAX_RANGE_GROUPS
            scenario["range_status"] = ("Computed" if keys and compute else
                                        "Not_computed_group_budget" if keys else "No_assessed_candidates")
            scenario["minimum_allocated_relative_bp_mass_for_ranges"] = (
                optimum*optimal_fraction*scale*float(lengths.sum()) if keys else None)
            group_ranges = []
            if compute:
                B = np.vstack([M, -c])
                rhs = np.r_[b, -optimal_fraction*optimum]
                for i,v in enumerate(keys):
                    objective = np.zeros(len(keys))
                    objective[i] = 1
                    if total_mass:
                        _, lo, g1 = _solve(objective, B, rhs, deadline)
                        _, neg_hi, g2 = _solve(-objective, B, rhs, deadline)
                        gap = max(gap, g1, g2)
                        lo, hi = max(0., lo*scale), max(0., -neg_hi*scale)
                    else:
                        lo = hi = 0.
                    _require(lo <= hi + TOL*scale, "Inconsistent joint coefficient range.")
                    group_ranges.append(dict(group_id=f"G{i+1}", minimum_sum=lo, maximum_sum=hi))
                    for j in groups[v]:
                        cand = candidates[j]
                        ranges.append(dict(candidate_id=cand["candidate_id"], topology=cand["topology"],
                                           assessment_status=cand["capacity_status"], group_id=f"G{i+1}",
                                           range_status="Computed", minimum=lo if len(groups[v]) == 1 else 0.,
                                           maximum=hi, single_candidate_ceiling=cand["conditional_relative_ceiling"]))
            else:
                for i,v in enumerate(keys):
                    for j in groups[v]:
                        cand = candidates[j]
                        ranges.append(dict(candidate_id=cand["candidate_id"], topology=cand["topology"],
                                           assessment_status=cand["capacity_status"], group_id=f"G{i+1}",
                                           range_status="Not_computed_group_budget", minimum=None, maximum=None,
                                           single_candidate_ceiling=cand["conditional_relative_ceiling"]))
            for j in selected:
                cand = candidates[j]
                if cand["candidate_id"] in unassessed:
                    ranges.append(dict(candidate_id=cand["candidate_id"], topology=cand["topology"],
                                       assessment_status=cand["capacity_status"], group_id=None,
                                       range_status="Not_assessed", minimum=None, maximum=None,
                                       single_candidate_ceiling=None))
            scenario["group_ranges"] = group_ranges
            scenario["maximum_solver_primal_dual_gap_normalized"] = gap
        scenarios.append(scenario)
    n = len(assessed)
    return dict(schema_version=1, method=METHOD, scope=SCOPE,
                sample=dosage["sample"], assembly=dosage["assembly"], graph_sha256=dosage["graph_sha256"],
                source_dosage_sha256=_digest(dosage), baseline_primary_depth=dosage["baseline_primary_depth"],
                parameters=dict(optimal_fraction=optimal_fraction, maximum_range_groups=MAX_RANGE_GROUPS,
                                solver="scipy.optimize.linprog highs", scipy_version=scipy.__version__,
                                time_budget_seconds=TIME_BUDGET_SECONDS, normalized_certificate_tolerance=TOL,
                                relative_depth_scale=scale),
                n_assessed_segments=n, assessed_segments=[r["segment_id"] for r in assessed],
                unassessed_segments=[r for r in dosage["segment_depth"] if r["capacity_status"]!="Assessed"],
                circular_search=dosage["circular_search"], open_search=dosage["open_search"],
                scenarios=scenarios, joint_candidate_ranges=ranges,
                absolute_copy_number="Not_assessed", physical_localisation="Not_assessed")
