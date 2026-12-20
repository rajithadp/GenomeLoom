"""Invented LP examples with analytically known bounds and optional UI."""
import copy
import json

import pytest

pytest.importorskip("scipy")

from genomeloom import joint_dosage
from genomeloom.relative_dosage import METHOD


def fixture(depths, paths, *, missing=()):
    rows = []
    for i, d in enumerate(depths):
        sid = f"S{i}"
        rows.append(dict(segment_id=sid,length_bp=1000,start0=1000*i,end0=1000*(i+1),
                         chrom="chr8",mean_primary_depth=d,relative_depth=d,
                         capacity_status="Below_minimum_segment_length" if i in missing else "Assessed"))
    candidates = []
    for k,(topology, mult) in enumerate(paths):
        used, omitted = [], []
        for i,n in enumerate(mult):
            if not n:
                continue
            if i in missing:
                omitted.append(dict(segment_id=f"S{i}",occurrences=n,reason=rows[i]["capacity_status"]))
            else:
                used.append(dict(segment_id=f"S{i}",occurrences=n,relative_depth=depths[i],
                                 relative_depth_per_occurrence=depths[i]/n))
        candidates.append(dict(candidate_id=f"P{k}",topology=topology,traversal_length_bp=1000*sum(mult),
            capacity_status="Not_assessed" if not used else "Partial" if omitted else "All_segments_assessed",
            conditional_relative_ceiling=min((r["relative_depth_per_occurrence"] for r in used),default=None),
            assessed_segments=used,unassessed_segments=omitted))
    return dict(schema_version=1,method=METHOD,baseline_primary_depth=1.,sample="Invented",assembly="Synthetic",
                graph_sha256="invented",segment_depth=rows,candidate_dosage=candidates,
                circular_search={"status":"Complete_within_declared_bounds"},
                open_search={"status":"Complete_within_declared_bounds"})


def run(d, fraction=1):
    return joint_dosage.joint_depth_allocation(d,optimal_fraction=fraction)


def ranges(r):
    return {c["candidate_id"]:c for c in r["joint_candidate_ranges"]}


def test_mixed_model_uses_common_denominator_and_keeps_unexplained():
    d=fixture([10,8,2],[("Circular",[1,0,0]),("Open",[1,1,0])])
    old=copy.deepcopy(d)
    r=run(d)
    assert d==old
    assert [s["maximum_allocated_fraction"] for s in r["scenarios"]]==pytest.approx([0.5,0.8,0.9])
    assert [s["total_assessed_relative_bp_mass"] for s in r["scenarios"]]==[20000]*3
    assert (ranges(r)["P0"]["minimum"],ranges(r)["P0"]["maximum"])==pytest.approx((2,2))
    assert (ranges(r)["P1"]["minimum"],ranges(r)["P1"]["maximum"])==pytest.approx((8,8))
    assert r["scenarios"][-1]["example_segment_allocation"][-1]["unallocated_relative_depth"]==2
    assert json.loads(json.dumps(r,allow_nan=False))==r


def test_repeated_occurrence_and_near_optimum_ranges():
    r=run(fixture([10,8],[("Circular",[1,0]),("Open",[2,1])]),0.99)
    assert r["scenarios"][-1]["maximum_allocated_relative_bp_mass"]==pytest.approx(15000)
    assert (ranges(r)["P0"]["minimum"],ranges(r)["P0"]["maximum"])==pytest.approx((0,.3))
    assert (ranges(r)["P1"]["minimum"],ranges(r)["P1"]["maximum"])==pytest.approx((4.85,5))


def test_equal_columns_across_topologies_remain_ambiguous():
    r=run(fixture([10,8],[("Circular",[1,1]),("Open",[1,1])]))
    joint=r["scenarios"][-1]
    assert joint["n_distinct_assessed_profiles"]==joint["numerical_matrix_rank"]==1
    assert joint["n_candidate_columns_minus_rank"]==1
    assert joint["group_ranges"][0]["minimum_sum"]==pytest.approx(8)
    assert joint["group_ranges"][0]["maximum_sum"]==pytest.approx(8)
    assert all(c["minimum"]==0 and c["maximum"]==pytest.approx(8) for c in ranges(r).values())


def test_rank_deficiency_with_distinct_columns():
    r=run(fixture([4,4],[("Circular",[1,0]),("Open",[0,1]),("Open",[1,1])]))
    assert r["scenarios"][-1]["numerical_matrix_rank"]==2
    assert r["scenarios"][-1]["n_distinct_assessed_profiles"]==3
    assert all(c["minimum"]==pytest.approx(0) and c["maximum"]==pytest.approx(4) for c in ranges(r).values())


def test_excluded_segment_and_unbounded_unassessed_column():
    r=run(fixture([4,999],[("Circular",[1,1]),("Open",[0,1])],missing=(1,)))
    assert ranges(r)["P0"]["assessment_status"]=="Partial"
    assert ranges(r)["P0"]["minimum"]==pytest.approx(4)
    assert ranges(r)["P1"]["minimum"] is None and ranges(r)["P1"]["maximum"] is None
    assert ranges(r)["P1"]["range_status"]=="Not_assessed"
    assert r["scenarios"][-1]["unassessed_candidate_ids"]==["P1"]


def test_zero_depth_and_no_candidates():
    r=run(fixture([0,0],[("Circular",[1,0]),("Open",[0,1])]))
    assert r["scenarios"][-1]["maximum_allocated_fraction"] is None
    assert ranges(r)["P0"]["maximum"]==ranges(r)["P1"]["maximum"]==0
    r=run(fixture([3],[]))
    assert r["scenarios"][-1]["maximum_allocated_fraction"]==0
    assert not r["joint_candidate_ranges"]
    r=run(fixture([3],[("Open",[1])],missing=(0,)))
    assert r["scenarios"][-1]["maximum_allocated_fraction"] is None
    assert ranges(r)["P0"]["maximum"] is None


def test_range_budget_preserves_summary(monkeypatch):
    monkeypatch.setattr(joint_dosage,"MAX_RANGE_GROUPS",1)
    r=run(fixture([4,4],[("Circular",[1,0]),("Open",[0,1])]))
    assert r["scenarios"][-1]["maximum_allocated_fraction"]==pytest.approx(1)
    assert r["scenarios"][-1]["range_status"]=="Not_computed_group_budget"
    assert all(c["minimum"] is None and c["maximum"] is None for c in ranges(r).values())


def test_input_rejection():
    d=fixture([4],[("Circular",[1])])
    for change in ("duplicate","ratio","ceiling","length","missing"):
        bad=copy.deepcopy(d)
        if change=="duplicate": bad["candidate_dosage"]*=2
        if change=="ratio": bad["segment_depth"][0]["relative_depth"]=5
        if change=="ceiling": bad["candidate_dosage"][0]["conditional_relative_ceiling"]=9
        if change=="length": bad["candidate_dosage"][0]["traversal_length_bp"]=1
        if change=="missing": bad["candidate_dosage"][0]["assessed_segments"][0]["segment_id"]="bad"
        with pytest.raises(ValueError):
            run(bad)
    with pytest.raises(ValueError):
        run(d,0.5)


def test_opt_in_view_and_scope():
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest
    d=fixture([10,8],[("Circular",[1,0]),("Open",[1,1])])
    at=AppTest.from_string(
        "import json\nfrom genomeloom.joint_dosage_view import show_joint_dosage\n"
        "show_joint_dosage(json.loads(%r), 'fixture')" % json.dumps(d)).run()
    assert not at.error and not at.exception and not at.dataframe
    at.button(key="joint_dosage_run_fixture").click().run()
    assert not at.error and not at.exception and len(at.dataframe)==2
    at.number_input(key="joint_dosage_fraction_fixture").set_value(95).run()
    assert not at.error and not at.exception and not at.dataframe
