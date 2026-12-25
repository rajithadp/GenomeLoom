"""Invented reference-run topology fixtures and independent pair checks."""
from copy import deepcopy
import random

import pytest

from genomeloom.reference_run_search import ReferenceRunLimits, reconstruct_reference_runs
from genomeloom.reference_run_topology import (
    ReferenceRunComparisonLimits, compare_reference_run_topologies,
    reconstruct_and_compare_reference_runs,
)
from validation.validate_reference_run_topology import audit_comparison, lap_oracle
from tests.test_reference_run_search import seg, edge, graph, partition


def loop_graph(n=1, chains=()):
    atoms, refs=partition("B","chr1",n)
    for s in atoms:
        s["start0"]+=10
        s["end0"]+=10
    return graph([seg("A","chr1",0,10),*atoms,seg("Z","chr1",10*(n+1),10*(n+2))],
        refs+[edge("left","A","R","B0","L","reference"),
              edge("right",f"B{n-1}","R","Z","L","reference"),
              edge("loop",f"B{n-1}","R","B0","L")],chains)


def run(g, limits=ReferenceRunLimits(4), comparison_limits=ReferenceRunComparisonLimits()):
    report,comparison=reconstruct_and_compare_reference_runs(g,limits,limits=comparison_limits)
    audit=audit_comparison(report,comparison)
    assert audit["lap_oracle"]==("PASS" if comparison["full_lap_pairs"] is not None
                                 else "Not_assessed_comparison_work_limit")
    assert audit["variant_oracle"]==("PASS" if comparison["variant_comparison"]["status"]=="Compared_explored_candidates"
                                     else "Not_assessed_comparison_work_limit")
    return report,comparison


def test_partitioned_full_lap_including_closing_edge_and_return():
    g=loop_graph(40)
    r,c=run(g,ReferenceRunLimits(3,3))
    assert r["n_circular_candidates"]==1 and r["n_open_candidates"]==2
    assert c["n_circles_with_full_lap"]==1 and c["n_opens_with_full_lap"]==2
    assert c["n_full_lap_pairs"]==2
    # Return windows can begin at multiple atoms in the repeated run.
    assert c["n_full_lap_windows"]==120
    circle=r["circular_candidates"][0]
    assert circle["fragment_occurrences"]==40
    for pair in c["full_lap_pairs"]:
        w=pair["first_window"]
        assert w["return_atom_occurrence"]-w["start_atom_occurrence"]==40
        assert w["open_path_end0"]-w["open_path_start0"]==400
    assert c["physical_localisation"]=="Not_assessed"
    assert c["circular_comparison"][0]["minimum_open_reference_runs_for_full_lap"]==2
    assert c["circular_comparison"][0]["minimum_open_atom_occurrences_for_full_lap"]==41


def test_full_lap_requires_one_more_run_and_repeat_allowed():
    _,a=run(loop_graph(),ReferenceRunLimits(1,3))
    assert a["circular_comparison"][0]["full_lap_exclusion_reasons"]==["Reference_run_limit"]
    _,b=run(loop_graph(),ReferenceRunLimits(3,1))
    assert b["circular_comparison"][0]["full_lap_exclusion_reasons"]==["Atom_multiplicity_limit"]
    assert b["circular_comparison"][0]["full_lap_status"]=="Full_lap_excluded_by_declared_structural_bounds"
    _,c=run(loop_graph(),ReferenceRunLimits(1,1))
    assert len(c["circular_comparison"][0]["full_lap_exclusion_reasons"])==2


def test_repeated_windows_and_chain_compatibility():
    chains=[dict(id="short",segments=["B0+","B0+"],junctions=["loop"]),
            dict(id="long",segments=["B0+"]*3,junctions=["loop"]*2)]
    r,c=run(loop_graph(chains=chains),ReferenceRunLimits(3,3))
    assert c["n_full_lap_windows"]==3
    assert sorted(x["n_full_lap_windows"] for x in c["full_lap_pairs"])==[1,2]
    assert sorted(x["n_circle_only_matched_chains"] for x in c["full_lap_pairs"])==[0,1]
    assert len(c["circular_comparison"][0]["full_lap_open_ids_covering_all_circle_matched_chains"])==1
    assert c["chain_comparison"]["counts"]=={"Both_explored_topologies":2}


def test_variant_coverage_does_not_imply_ordered_lap():
    # A branching loop lets an open walk traverse all variant types
    # while not consuming every occurrence of a repeated edge in a circle.
    g=loop_graph()
    g["segments"] += [seg("C","chr2",0,10),seg("D","chr3",0,10)]
    g["junctions"] += [edge("BC","B0","R","C","L"),edge("CB","C","R","B0","L"),
                       edge("BD","B0","R","D","L"),edge("DB","D","R","B0","L")]
    _,c=run(g,ReferenceRunLimits(6,4))
    assert any(set(x["all_variant_types_open_ids"])-set(x["all_variant_multiplicities_open_ids"])
               for x in c["circular_comparison"])
    assert any(set(x["all_variant_multiplicities_open_ids"])-set(x["full_lap_open_ids"])
               for x in c["circular_comparison"])


def test_partial_is_not_complete_absence():
    g=loop_graph()
    g["segments"].extend([seg("00","chr3",0,10),seg("01","chr4",0,10)])
    g["junctions"].append(edge("DE","00","R","01","L"))
    r,c=run(g,ReferenceRunLimits(4,3,max_candidates=1))
    assert not c["both_searches_complete_within_bounds"]
    assert r["open_search"]["stop_reason"]=="Candidate_limit"
    assert c["n_circular_candidates"]==1 and c["n_full_lap_pairs"]==0
    assert c["circular_comparison"][0]["full_lap_status"]=="No_full_lap_found_in_partial_open_set"


def test_replay_rejects_modified_metadata():
    g=loop_graph()
    r=reconstruct_reference_runs(g)
    saved=deepcopy(r)
    c=compare_reference_run_topologies(r)
    assert r==saved and g==saved["source_graph"]
    assert c["graph_sha256"]==r["graph_sha256"]
    r["open_candidates"][0]["traversal_length_bp"]+=1
    with pytest.raises(ValueError,match="replay"):
        compare_reference_run_topologies(r)


def test_comparison_work_limits_do_not_emit_partial_negatives():
    r,c=run(loop_graph(),comparison_limits=ReferenceRunComparisonLimits(1,1))
    assert c["full_lap_pairs"] is None and c["n_full_lap_windows"] is None
    assert c["circular_comparison"][0]["full_lap_status"]=="Not_assessed_work_limit"
    assert c["circular_comparison"][0]["all_variant_types_open_ids"] is None
    assert c["circular_comparison"][0]["variant_coverage_status"]=="Not_assessed_work_limit"
    assert lap_oracle(r,max_work=1) is None


def test_empty_open_inventory_and_no_vacuous_chain_claim():
    g=graph([seg("B","chr1",0,10)],[edge("loop","B","R","B","L")])
    _,c=run(g)
    row=c["circular_comparison"][0]
    assert row["full_lap_status"]=="No_full_lap_in_complete_bounded_open_set"
    assert row["full_lap_open_ids_covering_all_circle_matched_chains"] is None
    assert c["n_full_lap_pairs"]==0


def test_chain_cap_preserves_lap_geometric_witness(monkeypatch):
    import genomeloom.reference_run_search as rr
    monkeypatch.setattr(rr,"MAX_CHAIN_WORK",1)
    g=loop_graph(chains=[dict(id="read",segments=["B0+","B0+"],junctions=["loop"])])
    _,c=run(g)
    assert c["n_full_lap_pairs"]>0
    assert all(p["n_shared_matched_chains"] is None for p in c["full_lap_pairs"])
    assert c["circular_comparison"][0]["full_lap_open_ids_covering_all_circle_matched_chains"] is None


@pytest.mark.parametrize("limits",[ReferenceRunComparisonLimits(0),ReferenceRunComparisonLimits(1,True),
                                   ReferenceRunComparisonLimits(100_000_001)])
def test_invalid_work_bounds(limits):
    with pytest.raises(ValueError):
        reconstruct_and_compare_reference_runs(loop_graph(),limits=limits)


def test_random_small_graphs_against_pattern_oracle():
    rng=random.Random(652)
    atoms=[seg("A","chr1",0,10),seg("B","chr2",0,10),seg("C","chr3",0,10)]
    ports=[(s["id"],side) for s in atoms for side in ("L","R")]
    pairs=[(a,b) for i,a in enumerate(ports) for b in ports[i:]]
    for _ in range(30):
        g=graph(atoms,[edge(f"J{i}",*a,*b) for i,(a,b) in enumerate(rng.sample(pairs,4))])
        run(g,ReferenceRunLimits(4,2))
