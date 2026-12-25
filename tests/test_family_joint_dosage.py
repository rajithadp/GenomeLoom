"""Invented fixtures for fixed-atom joint family attribution and scenario isolation."""
from copy import deepcopy

import pytest

pytest.importorskip("scipy")

from genomeloom.candidate_prioritisation import family_id
from genomeloom.family_joint_dosage import atom_inventory, family_columns, fit_layer
from validation.validate_family_joint_dosage import audit_layer, layer_inventory


def family(runs,topology="circular"):
    return dict(sample="Invented",assembly="Synthetic",topology=topology,
                family_id=family_id("Invented","Synthetic",topology=="circular",tuple(runs)),
                exact_reference_runs=[list(s) for s in runs],review_order=1,review_tier="Invented",
                traversal_length_bp=sum(b-a for _,a,b,_ in runs),reference_run_occurrences=len(runs))


def fit(fs,raw,fraction=1.,selected=None):
    atoms=atom_inventory(raw,1.,{"chr8":100000})
    cols=family_columns(fs,atoms)
    ids=list(cols) if selected is None else selected
    r=fit_layer(atoms,cols,ids,optimal_fraction=fraction)
    oracle={f["family_id"]:(f["topology"],tuple(
        sum(c==a["chrom"] and lo<=a["start0"] and a["end0"]<=hi for c,lo,hi,_ in f["exact_reference_runs"])
        for a in atoms)) for f in fs}
    assert audit_layer(atoms,oracle,ids,r,fraction)["mode_objectives"]==3
    return atoms,cols,r


def test_identical_cross_topology_profile_is_not_identifiable():
    fs=[family([("chr8",0,1000,"+")],t) for t in ("circular","open")]
    _,_,r=fit(fs,[("chr8",0,1000,10000)])
    j=r["modes"][-1]
    assert j["n_vectors_shared_between_topologies"]==1
    assert j["maximum_allocated_fraction"]==pytest.approx(1)
    assert j["numerical_matrix_rank"]==1 and j["n_topology_specific_groups"]==2
    for p in r["topology_ranges"]:
        assert p["minimum_allocated_relative_bp_mass"]==pytest.approx(0)
        assert p["maximum_allocated_relative_bp_mass"]==pytest.approx(10000)
    for f in r["families"]:
        assert f["minimum_coefficient"]==pytest.approx(0)
        assert f["maximum_coefficient"]==pytest.approx(10)


def test_same_topology_profiles_pool_but_members_not_identifiable():
    fs=[family([("chr8",0,1000,"+"),("chr8",2000,3000,d)]) for d in ("+","-")]
    _,_,r=fit(fs,[("chr8",0,1000,10000),("chr8",2000,3000,6000)])
    assert len(r["groups"])==1
    g=r["groups"][0]
    assert g["minimum_coefficient_sum"]==pytest.approx(6)
    assert g["maximum_coefficient_sum"]==pytest.approx(6)
    assert all(f["minimum_coefficient"]==0 and f["maximum_coefficient"]==pytest.approx(6) for f in r["families"])


def test_shared_depth_and_multiplicity_caps():
    fs=[family([("chr8",0,1000,"+"),("chr8",0,1000,"-")]),
        family([("chr8",0,1000,"+"),("chr8",1000,2000,"+")],"open")]
    _,_,r=fit(fs,[("chr8",0,1000,10000),("chr8",1000,2000,6000),("chr8",3000,4000,4000)])
    j=r["modes"][-1]
    assert j["maximum_allocated_relative_bp_mass"]==pytest.approx(16000)
    assert j["maximum_allocated_fraction"]==pytest.approx(.8)
    c={f["topology"]:f for f in r["families"]}
    assert c["circular"]["minimum_coefficient"]==pytest.approx(2)
    assert c["open"]["minimum_coefficient"]==pytest.approx(6)
    p={v["topology"]:v for v in r["topology_ranges"]}
    assert p["circular"]["maximum_allocated_relative_bp_mass"]==pytest.approx(4000)
    assert p["open"]["minimum_allocated_relative_bp_mass"]==pytest.approx(12000)


def test_partial_small_atoms_and_no_assessed_profile():
    fs=[family([("chr8",0,1010,"+")]),family([("chr8",1000,1010,"+")],"open")]
    _,cols,r=fit(fs,[("chr8",0,1000,8000),("chr8",1000,1010,10)])
    assert [a for a in cols.values() if a["status"]=="Partial"]
    q={x["topology"]:x for x in r["families"]}
    assert q["circular"]["atom_assessment"]=="Partial"
    assert q["circular"]["assessed_traversal_fraction"]==pytest.approx(1000/1010)
    assert q["open"]["range_status"]=="Not_assessed" and q["open"]["maximum_coefficient"] is None
    assert r["modes"][-1]["maximum_allocated_relative_bp_mass"]==pytest.approx(8000)


def test_zero_signal_is_measured_not_missing():
    fs=[family([("chr8",0,1000,"+")])]
    _,_,r=fit(fs,[("chr8",0,1000,0)])
    assert r["modes"][-1]["status"]=="No_positive_measured_signal"
    assert r["modes"][-1]["maximum_allocated_fraction"] is None
    assert r["families"][0]["maximum_coefficient"]==0


def test_same_denominator_and_no_cross_layer_pooling():
    fs=[family([("chr8",0,1000,"+")]),family([("chr8",1000,2000,"+")],"open")]
    raw=[("chr8",0,1000,9000),("chr8",1000,2000,1000)]
    _,_,a=fit(fs,raw,selected=[fs[0]["family_id"]])
    _,_,b=fit(fs,raw,selected=[fs[1]["family_id"]])
    assert [v["total_assessed_relative_bp_mass"] for v in a["modes"]+b["modes"]]==[10000]*6
    assert a["modes"][-1]["maximum_allocated_fraction"]==pytest.approx(.9)
    assert b["modes"][-1]["maximum_allocated_fraction"]==pytest.approx(.1)
    assert [f["family_id"] for f in a["families"]]==[fs[0]["family_id"]]
    assert [f["family_id"] for f in b["families"]]==[fs[1]["family_id"]]


def test_empty_layer_is_not_an_absence_call():
    f=family([("chr8",0,1000,"+")])
    _,_,r=fit([f],[("chr8",0,1000,9000)],selected=[])
    assert r["modes"][-1]["status"]=="No_assessed_families"
    assert not r["families"] and not r["groups"]


def test_near_optimal_ranges_expand():
    fs=[family([("chr8",0,1000,"+")]),family([("chr8",1000,2000,"+")],"open")]
    _,_,r=fit(fs,[("chr8",0,1000,10000),("chr8",1000,2000,10000)],fraction=.9)
    assert all(x["minimum_coefficient"]==pytest.approx(8) and x["maximum_coefficient"]==pytest.approx(10)
               for x in r["families"])


@pytest.mark.parametrize("raw",[
    [("chr8",0,1000,1000),("chr8",500,2000,100)],
    [("chr8",0,1000,-1)],
    [("chr8",0,1000,1.5)],
])
def test_bad_atoms_rejected(raw):
    with pytest.raises(ValueError):
        atom_inventory(raw,1,{"chr8":100000})


def test_atom_crossing_and_missing_mass_rejected():
    f=family([("chr8",0,1000,"+")])
    with pytest.raises(ValueError,match="crosses"):
        family_columns([f],atom_inventory([("chr8",0,1500,1000)],1,{"chr8":100000}))
    with pytest.raises(ValueError,match="tile"):
        family_columns([f],atom_inventory([("chr8",0,500,1000)],1,{"chr8":100000}))


def test_group_budget_retains_pooled_ranges(monkeypatch):
    monkeypatch.setattr("genomeloom.family_joint_dosage.MAX_RANGE_GROUPS",1)
    fs=[family([("chr8",0,1000,"+")]),family([("chr8",1000,2000,"+")],"open")]
    _,_,r=fit(fs,[("chr8",0,1000,10000),("chr8",1000,2000,10000)])
    assert r["modes"][-1]["range_status"]=="Not_computed_group_budget"
    assert all(x["maximum_coefficient"] is None for x in r["families"])
    assert all(x["minimum_allocated_relative_bp_mass"]==pytest.approx(10000) for x in r["topology_ranges"])


def test_layer_membership_rejects_graph_mismatch_counts_and_duplicates():
    f=family([("chr8",0,1000,"+")]);fid=f["family_id"]
    cols={"Invented":{fid:{"topology":"circular"}}}
    s=dict(sample="Invented",scenario_id="strict",max_reference_runs="4",graph_sha256="g",
           indel_budget_bp="",design="strict",circular_search="Complete",open_search="Truncated",
           n_circular_candidates="1",n_open_candidates="0")
    o=dict(sample="Invented",scenario_id="strict",max_reference_runs="4",graph_sha256="g",
           indel_budget_bp="",design="strict",family_id=fid,topology="circular",candidate_search_status="Complete")
    assert layer_inventory([s],[o],cols)["Invented","strict",4][1]==[fid]
    with pytest.raises(ValueError,match="graph"):
        layer_inventory([s],[dict(o,graph_sha256="other")],cols)
    with pytest.raises(ValueError,match="count"):
        layer_inventory([s],[],cols)
    with pytest.raises(ValueError,match="Duplicate"):
        layer_inventory([s],[o,o],cols)
    with pytest.raises(ValueError,match="status"):
        layer_inventory([s],[dict(o,candidate_search_status="Truncated")],cols)


def test_independent_audit_detects_changed_objective_and_membership():
    fs=[family([("chr8",0,1000,"+")])]
    atoms,cols,r=fit(fs,[("chr8",0,1000,10000)])
    oracle={f:(v["topology"],v["multiplicities"]) for f,v in cols.items()}
    mutated=deepcopy(r);mutated["modes"][-1]["maximum_allocated_relative_bp_mass"]+=100
    with pytest.raises(ValueError,match="objective"):
        audit_layer(atoms,oracle,list(cols),mutated,1.)
    mutated=deepcopy(r);mutated["groups"][0]["family_ids"]=[]
    with pytest.raises(ValueError,match="membership"):
        audit_layer(atoms,oracle,list(cols),mutated,1.)


def test_independent_atom_vector_across_collinear_run_boundary():
    from validation.validate_family_joint_dosage import independent_atom_vector
    f=family([("chr8",0,500,"+"),("chr8",500,1000,"-")])
    atoms=atom_inventory([("chr8",0,1000,10000)],1,{"chr8":100000})
    assert independent_atom_vector(f["exact_reference_runs"],atoms)==(1,)
    assert family_columns([f],atoms)[f["family_id"]]["multiplicities"]==(1,)
    f=family([("chr8",0,500,"+")])
    with pytest.raises(ValueError,match="changes"):
        independent_atom_vector(f["exact_reference_runs"],atoms)
