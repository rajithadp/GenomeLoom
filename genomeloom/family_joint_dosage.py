"""Experimental topology-specific joint relative-depth capacity on fixed live atoms."""
from __future__ import annotations

from collections import defaultdict
import math
import time

import numpy as np

from genomeloom.family_dosage import digest, profile_inventory
from genomeloom.joint_dosage import _solve, TOL

SCOPE = (
    "Separate graph-and-reference-run-bound layers; only emitted families of that layer are eligible. "
    "Fixed disjoint live measured atoms per sample, >=1 kb within autosomal baseline; all modes use "
    "the same assessed universe including atoms outside emitted paths. Nonnegative baseline-depth "
    "equivalent coefficients with multiplicity-weighted sum <= observed relative depth in each atom. "
    "Maximize length-weighted allocated signal, no background subtraction or read-chain allocation. "
    "Identical assessed profiles within topology are grouped; identical profiles across topologies "
    "remain separate variables, so topology contribution ranges account for their interchangeability. "
    "Ranges condition on the chosen fraction of the joint optimum. Unassessed atoms and nonemitted "
    "paths are unconstrained or excluded as declared; truncation never establishes absence. "
    "Neither allocations nor ranges estimate absolute CN, physical molecules, biological fractions, "
    "statistical confidence, or topology/localisation. No change to family review order."
)
MIN_ATOM_BP = 1000
MAX_ATOMS = 256
MAX_LAYER_FAMILIES = 1000
MAX_RANGE_GROUPS = 120
TIME_BUDGET_SECONDS = 120
MODES = ("circular", "open", "joint")


def _check(ok, msg):
    if not ok:
        raise ValueError(msg)


def atom_inventory(raw, baseline, autosome_lengths):
    """Fixed sample-wide nonoverlapping atom universe; exact counts, no interpolation."""
    _check(type(baseline) in (int, float) and math.isfinite(baseline) and baseline > 0,
           "Positive measured primary-depth baseline required.")
    _check(0 < len(raw) <= MAX_ATOMS, "Atom inventory exceeds bound or is empty.")
    atoms = []
    prev = None
    for i, (c, a, b, count) in enumerate(sorted(raw)):
        _check(isinstance(c, str) and c and type(a) is int and type(b) is int
               and type(count) is int and 0 <= a < b <= 10**12 and 0 <= count <= 10**15,
               "Invalid measured atom.")
        _check(prev is None or prev[0] != c or prev[2] <= a, "Overlapping measured atoms.")
        status = ("Outside_autosomal_baseline" if c not in autosome_lengths or b > autosome_lengths[c]
                  else "Below_minimum_atom_length" if b-a < MIN_ATOM_BP else "Assessed")
        atoms.append(dict(atom_id=f"D{i+1}", chrom=c, start0=a, end0=b, length_bp=b-a,
                          matched_primary_alignment_bases=count, capacity_status=status,
                          relative_depth=(count/(b-a)/baseline if status == "Assessed" else None)))
        prev = (c, a, b)
    return atoms


def family_columns(families, atoms):
    """Validate identities and project the full coordinate footprint on exact atoms."""
    groups, members = profile_inventory(families)
    sample_assembly = {(f["sample"], f["assembly"]) for f, _ in members}
    _check(len(sample_assembly) == 1, "Do not combine distinct sample or assembly inventories.")
    vectors = {}
    for pid, group in groups.items():
        v = []
        for r in atoms:
            c,a,b = (r[n] for n in ("chrom","start0","end0"))
            n = 0
            for chrom, lo, hi, m in group["profile"]:
                if c == chrom and a < hi and lo < b:
                    _check(lo <= a < b <= hi, "Atom crosses a family multiplicity boundary.")
                    _check(n == 0, "Overlapping footprint intervals.")
                    n = m
            v.append(n)
        _check(sum(m*r["length_bp"] for m,r in zip(v,atoms)) ==
               sum((b-a)*n for _,a,b,n in group["profile"]), "Atoms do not tile family traversal.")
        vectors[pid] = tuple(v)
    out = {}
    for f,pid in members:
        v = vectors[pid]
        used = sum(n > 0 and r["capacity_status"] == "Assessed" for n,r in zip(v,atoms))
        missing = sum(n > 0 and r["capacity_status"] != "Assessed" for n,r in zip(v,atoms))
        status = "Not_assessed" if not used else "Partial" if missing else "All_atoms_assessed"
        out[f["family_id"]] = dict(topology=f["topology"], full_profile_id=pid,
            multiplicities=v, status=status,
            assessed_traversal_bp=sum(n*r["length_bp"] for n,r in zip(v,atoms) if r["capacity_status"] == "Assessed"),
            traversal_length_bp=f["traversal_length_bp"])
    return out


def _range(objective, B, rhs, deadline):
    if not np.any(objective):
        return (0., 0.)
    _, lo, _ = _solve(objective, B, rhs, deadline)
    _, neg_hi, _ = _solve(-objective, B, rhs, deadline)
    lo, hi = max(0.,lo), max(0.,-neg_hi)
    _check(lo <= hi + TOL, "Inconsistent coefficient range.")
    return lo, hi


def fit_layer(atoms, columns, family_ids, *, optimal_fraction=0.99):
    """Fit one emitted family inventory only; no merging across graph hypotheses."""
    _check(type(optimal_fraction) in (int,float) and math.isfinite(optimal_fraction)
           and .9 <= optimal_fraction <= 1, "Optimal fraction must be 0.90–1.00.")
    ids = sorted(family_ids)
    _check(len(ids) <= MAX_LAYER_FAMILIES and len(set(ids)) == len(ids)
           and all(i in columns for i in ids), "Invalid/oversized layer family inventory.")
    idx = [i for i,r in enumerate(atoms) if r["capacity_status"] == "Assessed"]
    rows = [atoms[i] for i in idx]
    depth = np.array([r["relative_depth"] for r in rows], dtype=float)
    lengths = np.array([r["length_bp"] for r in rows], dtype=float)
    scale = float(depth.max(initial=0)) or 1.
    w = lengths/lengths.sum() if len(lengths) else lengths
    b = depth/scale
    total_mass = float(lengths@depth)
    to_mass = scale*float(lengths.sum())
    deadline = time.monotonic()+TIME_BUDGET_SECONDS
    groups = defaultdict(list)
    no_measure = []
    for fid in ids:
        col = columns[fid]
        v = tuple(col["multiplicities"][i] for i in idx)
        _check(col["topology"] in MODES[:2], "Invalid family topology.")
        if any(v):
            groups[col["topology"],v].append(fid)
        else:
            no_measure.append(fid)
    all_keys = sorted(groups)
    group_ids = {k:"GL-joint-"+digest(k)[:24] for k in all_keys}
    _check(len(set(group_ids.values())) == len(all_keys), "Group ID collision.")
    mode_rows,group_rows,family_rows,atom_rows = [],[],[],[]
    pooled_rows = []
    optima = {}
    for mode in MODES:
        keys = [k for k in all_keys if mode == "joint" or k[0] == mode]
        chosen = [f for f in ids if mode == "joint" or columns[f]["topology"] == mode]
        M = np.array([v for _,v in keys],dtype=float).T if keys else np.zeros((len(rows),0))
        c = M.T@w
        if keys and total_mass:
            x, _, gap = _solve(-c,M,b,deadline)
        else:
            x, gap = np.zeros(len(keys)), 0.
        optimum = float(c@x)
        optima[mode] = optimum
        allocated = M@x*scale
        rank = int(np.linalg.matrix_rank(M)) if M.size else 0
        n_assessed = sum(len(groups[k]) for k in keys)
        row = dict(mode=mode,n_families=len(chosen),n_assessed_families=n_assessed,
            n_unassessed_families=len(chosen)-n_assessed,
            n_partially_assessed_families=sum(columns[f]["status"]=="Partial" for f in chosen),
            n_distinct_assessed_vectors=len({v for _,v in keys}),
            n_topology_specific_groups=len(keys),
            n_vectors_shared_between_topologies=len({v for t,v in keys if t=="circular"} &
                                                  {v for t,v in keys if t=="open"}),
            numerical_matrix_rank=rank, n_assessed_family_columns_minus_rank=n_assessed-rank,
            maximum_allocated_relative_bp_mass=optimum*to_mass,
            total_assessed_relative_bp_mass=total_mass,
            maximum_allocated_fraction=(optimum*to_mass/total_mass if total_mass else None),
            status="Allocated" if keys and total_mass else "No_positive_measured_signal" if keys else "No_assessed_families",
            normalized_objective_primal_dual_gap=gap)
        mode_rows.append(row)
        for r,y,z in zip(rows,depth,allocated):
            atom_rows.append(dict(mode=mode,atom_id=r["atom_id"],observed_relative_depth=float(y),
                                  allocated_relative_depth=float(z),unallocated_relative_depth=float(y-z)))
        if mode != "joint":
            continue
        row["range_status"] = ("Computed" if keys and len(keys)<=MAX_RANGE_GROUPS else
                               "Not_computed_group_budget" if keys else "No_assessed_families")
        row["minimum_relative_bp_mass_for_ranges"] = optimal_fraction*optimum*to_mass
        B = np.vstack([M,-c])
        rhs = np.r_[b,-optimal_fraction*optimum]
        # Topology contribution ranges in allocated signal units, not molecule coefficients.
        for topo in MODES[:2]:
            obj = c*np.array([t==topo for t,v in keys],dtype=float)
            lo,hi = _range(obj,B,rhs,deadline) if keys and total_mass else (0.,0.)
            pooled_rows.append(dict(topology=topo,minimum_allocated_relative_bp_mass=lo*to_mass,
                maximum_allocated_relative_bp_mass=hi*to_mass,
                minimum_fraction_of_total_measured_mass=lo*to_mass/total_mass if total_mass else None,
                maximum_fraction_of_total_measured_mass=hi*to_mass/total_mass if total_mass else None,
                example_allocated_relative_bp_mass=float(obj@x)*to_mass,
                status="Computed" if keys else "No_assessed_families"))
        for j,k in enumerate(keys):
            topo,v=k;members=groups[k]
            if row["range_status"]=="Computed":
                e=np.zeros(len(keys));e[j]=1.
                lo,hi=_range(e,B,rhs,deadline) if total_mass else (0.,0.)
                lo,hi=lo*scale,hi*scale
            else:
                lo=hi=None
            group_rows.append(dict(group_id=group_ids[k],topology=topo,
                assessed_multiplicities=list(v),family_ids=members,n_families=len(members),
                coefficient_sum_example=float(x[j]*scale),minimum_coefficient_sum=lo,maximum_coefficient_sum=hi,
                range_status=row["range_status"]))
            for f in members:
                family_rows.append(dict(family_id=f,topology=topo,full_profile_id=columns[f]["full_profile_id"],
                    group_id=group_ids[k],atom_assessment=columns[f]["status"],
                    assessed_traversal_fraction=columns[f]["assessed_traversal_bp"]/columns[f]["traversal_length_bp"],
                    range_status=row["range_status"],minimum_coefficient=lo if len(members)==1 or lo is None else 0.,
                    maximum_coefficient=hi))
        for f in no_measure:
            family_rows.append(dict(family_id=f,topology=columns[f]["topology"],full_profile_id=columns[f]["full_profile_id"],
                group_id=None,atom_assessment="Not_assessed",assessed_traversal_fraction=0.,
                range_status="Not_assessed",minimum_coefficient=None,maximum_coefficient=None))
    _check(optima["joint"]+TOL >= max(optima["circular"],optima["open"]),
           "Joint feasible set cannot have lower objective than a restricted model.")
    return dict(modes=mode_rows,groups=group_rows,families=sorted(family_rows,key=lambda r:r["family_id"]),
                atoms=atom_rows,topology_ranges=pooled_rows,assessed_atom_ids=[r["atom_id"] for r in rows])
