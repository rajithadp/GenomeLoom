"""Experimental topology comparison of a replayed reference-run report.

An embedding is an exact, contiguous traversal of one primitive circular lap,
including its closing junction and return to the same oriented atom, inside
an emitted exposed-port open walk. No graph inference, physical topology
classification, or abundance fitting. Variant type/multiplicity coverage is
weaker and is reported separately. Source report/schema are unmodified.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from copy import deepcopy
from dataclasses import asdict, dataclass
import hashlib

from genomeloom.reconstruction_engine import _json_bytes
from genomeloom.reference_run_search import (
    ReferenceRunLimits, reconstruct_reference_runs, _canonical_cycle,
)

METHOD = "GenomeLoom experimental reference-run topology comparison v0.1"
SCOPE = (
    "Exact full-lap windows in emitted exposed-port open walks, including the "
    "closing edge and repeated oriented start atom. Separate unordered variant "
    "type and multiplicity coverage. Reference-run and atom repeat bounds apply "
    "to both inventories. A positive embedding is a structural ambiguity "
    "witness, not proof of a physical linear molecule; absence in a bounded or "
    "truncated search is not proof of ecDNA. Chain compatibility is not read "
    "assignment, calibrated confidence or fitted dosage. No physical localisation."
)


@dataclass(frozen=True)
class ReferenceRunComparisonLimits:
    max_lap_token_work: int = 10_000_000
    max_variant_work: int = 5_000_000

    def validate(self):
        for name,value in asdict(self).items():
            if type(value) is not int or not 1<=value<=100_000_000:
                raise ValueError(f"{name} must be an integer in [1,100000000].")


def _tokens(c):
    return tuple(tuple(t) for t in c["canonical_tokens"])


def _windows(open_tokens, lengths):
    """Only windows returning to the same oriented atom with a known cycle size."""
    positions=defaultdict(list)
    for end,t in enumerate(open_tokens):
        for start in positions[t[:2]]:
            if end-start in lengths:
                yield start,end
        positions[t[:2]].append(end)


def _lap_analysis(circles, opens, limits, repeats):
    index={_tokens(c):c["id"] for c in circles}
    if len(index)!=len(circles):
        raise ValueError("Duplicate circular token inventory.")
    lengths={len(t) for t in index}
    ot={p["id"]:_tokens(p) for p in opens}
    # Each candidate window has <= repeats occurrences of any segment
    # (counting both orientations). Canonicalising compares rotations only at
    # minimal tokens in either direction. Conservative declared token-work
    # estimate; this is a deterministic computational guard, not a time estimate.
    work=sum(8*(repeats+1)*(end-start)
             for t in ot.values() for start,end in _windows(t,lengths))
    if work>limits.max_lap_token_work:
        return None,dict(status="Not_assessed_work_limit",token_work_upper_bound=work,
                         work_limit=limits.max_lap_token_work)
    pairs={}
    by_id={c["id"]:c for c in circles}
    for p in opens:
        t=ot[p["id"]]
        for start,end in _windows(t,lengths):
            w=t[start:end]
            key=_canonical_cycle(tuple(x[:2] for x in w),tuple(x[2] for x in w))
            cid=index.get(key)
            if cid is None:
                continue
            c=by_id[cid]
            a=p["fragments"][start]["path_start0"]
            b=p["fragments"][end]["path_start0"]
            if b-a!=c["traversal_length_bp"]:
                raise ValueError("Full-lap witness traversal length differs.")
            pair=(cid,p["id"])
            example=dict(start_atom_occurrence=start+1,return_atom_occurrence=end+1,
                         open_path_start0=a,open_path_end0=b,
                         returned_segment_id=t[start][0],returned_orientation=t[start][1])
            if pair not in pairs:
                pairs[pair]=dict(circular_id=cid,open_id=p["id"],n_full_lap_windows=1,
                                 first_window=example)
            else:
                pairs[pair]["n_full_lap_windows"]+=1
                # Deterministic first window in canonical open direction.
                if (start+1,end+1)<(pairs[pair]["first_window"]["start_atom_occurrence"],
                                     pairs[pair]["first_window"]["return_atom_occurrence"]):
                    pairs[pair]["first_window"]=example
    return pairs,dict(status="Compared_explored_candidates",token_work_upper_bound=work,
                      work_limit=limits.max_lap_token_work)


def _variant_analysis(circles, opens, variant_ids, limits):
    cc={c["id"]:Counter({j:n for j,n in c["junction_multiplicities"].items()
                        if j in variant_ids}) for c in circles}
    oc={p["id"]:Counter({j:n for j,n in p["junction_multiplicities"].items()
                        if j in variant_ids}) for p in opens}
    work=2*len(opens)*sum(len(v) for v in cc.values())
    if work>limits.max_variant_work:
        return None,None,dict(status="Not_assessed_work_limit",work_upper_bound=work,
                              work_limit=limits.max_variant_work)
    types=defaultdict(list)
    multiplicities=defaultdict(list)
    for cid,v in cc.items():
        for pid,w in oc.items():
            if all(j in w for j in v):
                types[cid].append(pid)
                if all(w[j]>=n for j,n in v.items()):
                    multiplicities[cid].append(pid)
    return types,multiplicities,dict(status="Compared_explored_candidates",work_upper_bound=work,
                                    work_limit=limits.max_variant_work)


def _chain_comparison(report):
    status=report["chain_comparison"]["status"]
    rows=[]
    for a in report["chain_comparison"]["assignments"]:
        ci,oi=a["circular_ids"],a["open_ids"]
        label=(status if status!="Compared_explored_candidates" else
               "Both_explored_topologies" if ci and oi else
               "Circular_only_within_explored_set" if ci else
               "Open_only_within_explored_set" if oi else "Neither_explored_topology")
        rows.append(dict(chain_id=a["chain_id"],circular_ids=ci,open_ids=oi,status=label))
    return dict(status=status,assignments=rows,counts=dict(sorted(Counter(
        a["status"] for a in rows).items())),
        scope="Exact compatibility with emitted graph walks; no probabilistic assignment or read count.")


def _necessary_full_lap_bounds(c, limits):
    # A full lap includes its closing edge and a second occurrence of the start
    # atom. Open runs = number of variant occurrences + 1. No native atom-count
    # limit applies; each atom's multiplicity still has a cap.
    runs=c["reference_run_occurrences"]+1
    repeat_ok=any(n<limits.max_segment_occurrences for n in c["segment_multiplicities"].values())
    reasons=[]
    if runs>limits.max_reference_runs:
        reasons.append("Reference_run_limit")
    if not repeat_ok:
        reasons.append("Atom_multiplicity_limit")
    return runs,reasons


def _negative_status(complete):
    return ("No_full_lap_in_complete_bounded_open_set" if complete
            else "No_full_lap_found_in_partial_open_set")


def _compare_replayed(report, limits):
    """Internal comparison: caller has just generated or exactly replayed report."""
    limits.validate()
    search_limits=ReferenceRunLimits(**report["limits"])
    circles=report["circular_candidates"]
    opens=report["open_candidates"]
    cids={c["id"]:c for c in circles}
    pids={p["id"]:p for p in opens}
    variants={j["id"] for j in report["source_graph"]["junctions"] if j["kind"]=="variant"}
    pairs,lap_status=_lap_analysis(circles,opens,limits,search_limits.max_segment_occurrences)
    types,multiplicities,variant_status=_variant_analysis(circles,opens,variants,limits)
    chain=_chain_comparison(report)
    chain_ok=chain["status"]=="Compared_explored_candidates"
    by_circle=defaultdict(list)
    by_open=defaultdict(list)
    if pairs is not None:
        for (cid,pid),pair in pairs.items():
            by_circle[cid].append(pid)
            by_open[pid].append(cid)
            if multiplicities is not None and pid not in multiplicities[cid]:
                raise ValueError("Full lap lacks required variant multiplicities.")
            if chain_ok:
                a=set(cids[cid]["chain_compatibility"]["matched_chain_ids"])
                b=set(pids[pid]["chain_compatibility"]["matched_chain_ids"])
                pair.update(n_shared_matched_chains=len(a&b),
                            n_circle_only_matched_chains=len(a-b),
                            n_open_only_matched_chains=len(b-a))
            else:
                pair.update(n_shared_matched_chains=None,n_circle_only_matched_chains=None,
                            n_open_only_matched_chains=None)
    open_complete=report["open_search"]["status"]=="Complete_within_declared_bounds"
    circle_complete=report["circular_search"]["status"]=="Complete_within_declared_bounds"
    rows=[]
    for c in circles:
        cid=c["id"]
        laps=None if pairs is None else sorted(by_circle[cid])
        vtypes=None if types is None else sorted(types[cid])
        vmults=None if multiplicities is None else sorted(multiplicities[cid])
        min_runs,reasons=_necessary_full_lap_bounds(c,search_limits)
        if laps and reasons:
            raise ValueError("Full-lap witness violates a necessary bound.")
        status=("Full_lap_embedded_in_explored_open_walk" if laps else
                "Full_lap_excluded_by_declared_structural_bounds" if reasons else
                "Not_assessed_work_limit" if laps is None else _negative_status(open_complete))
        coverage=("Not_assessed_work_limit" if vtypes is None else
                  "All_variant_multiplicities_present_in_explored_open_walk" if vmults else
                  "All_variant_types_present_in_explored_open_walk" if vtypes else
                  "No_variant_type_coverage_in_complete_bounded_open_set" if open_complete else
                  "No_variant_type_coverage_found_in_partial_open_set")
        # No vacuous all-chain coverage: only report it for circles with
        # at least one matched chain and available exact comparisons.
        all_chains=None
        if chain_ok and laps is not None and c["chain_compatibility"]["matched_chain_ids"]:
            all_chains=[pid for pid in laps if pairs[cid,pid]["n_circle_only_matched_chains"]==0]
        rows.append(dict(circular_id=cid,traversal_length_bp=c["traversal_length_bp"],
                         reference_run_occurrences=c["reference_run_occurrences"],
                         minimum_open_reference_runs_for_full_lap=min_runs,
                         minimum_open_atom_occurrences_for_full_lap=c["fragment_occurrences"]+1,
                         full_lap_exclusion_reasons=reasons,full_lap_status=status,
                         full_lap_open_ids=laps,all_variant_types_open_ids=vtypes,
                         all_variant_multiplicities_open_ids=vmults,variant_coverage_status=coverage,
                         full_lap_open_ids_covering_all_circle_matched_chains=all_chains))
    open_rows=[]
    for p in opens:
        pid=p["id"]
        hits=None if pairs is None else sorted(by_open[pid])
        status=("Not_assessed_work_limit" if hits is None else
                "Contains_full_lap_of_explored_circle" if hits else
                "No_full_lap_of_circle_in_complete_bounded_set" if circle_complete else
                "No_full_lap_of_circle_found_in_partial_set")
        open_rows.append(dict(open_id=pid,embedded_circular_ids=hits,status=status))
    return dict(schema_version=1,method=METHOD,scope=SCOPE,
        sample=report["source_graph"]["sample"],assembly=report["source_graph"]["assembly"],
        graph_sha256=report["graph_sha256"],
        source_run_report_sha256=hashlib.sha256(_json_bytes(report)).hexdigest(),
        reference_run_search_limits=deepcopy(report["limits"]),comparison_limits=asdict(limits),
        circular_search=deepcopy(report["circular_search"]),open_search=deepcopy(report["open_search"]),
        both_searches_complete_within_bounds=report["both_searches_complete_within_bounds"],
        n_circular_candidates=len(circles),n_open_candidates=len(opens),
        lap_comparison=lap_status,variant_comparison=variant_status,
        n_full_lap_pairs=None if pairs is None else len(pairs),
        n_full_lap_windows=None if pairs is None else sum(p["n_full_lap_windows"] for p in pairs.values()),
        n_circles_with_full_lap=None if pairs is None else sum(bool(r["full_lap_open_ids"]) for r in rows),
        n_opens_with_full_lap=None if pairs is None else sum(bool(r["embedded_circular_ids"]) for r in open_rows),
        full_lap_pairs=None if pairs is None else [pairs[k] for k in sorted(pairs)],
        circular_comparison=rows,open_comparison=open_rows,chain_comparison=chain,
        physical_localisation="Not_assessed")


def compare_reference_run_topologies(report, *, regions=None,
                                     limits=ReferenceRunComparisonLimits()):
    """Replay exact saved experimental report before comparing its inventories.

    Supply the same region list used to generate exposed-port annotations, if
    any. Refuse stale or edited candidate/search/chain metadata. This returns a
    separate comparison, not a native topology report or a new candidate set.
    """
    limits.validate()
    replay=reconstruct_reference_runs(report["source_graph"],
        ReferenceRunLimits(**report["limits"]),regions=regions)
    if replay!=report:
        raise ValueError("Reference-run report failed exact graph replay (including regions).")
    return _compare_replayed(replay,limits)


def reconstruct_and_compare_reference_runs(graph, search_limits=ReferenceRunLimits(), *,
                                           regions=None, limits=ReferenceRunComparisonLimits()):
    """Generate a fresh source report plus its separate topology comparison."""
    limits.validate()
    report=reconstruct_reference_runs(graph,search_limits,regions=regions)
    return report,_compare_replayed(report,limits)
