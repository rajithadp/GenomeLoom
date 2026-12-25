"""Invented fixtures for conditional structural compatibility and depth allocation."""
from copy import deepcopy

import pytest

pytest.importorskip("scipy")

from genomeloom.candidate_prioritisation import family_id
from genomeloom.family_joint_dosage import atom_inventory, family_columns
from genomeloom.family_structural_dosage import fit_structural_layer, structural_rows
from genomeloom.reference_run_search import ReferenceRunLimits, reconstruct_reference_runs
from validation.validate_family_structural_dosage import audit_lp, compatibility_oracle


def family(runs, topology="circular"):
    return dict(sample="Invented", assembly="Synthetic", topology=topology,
                family_id=family_id("Invented","Synthetic",topology=="circular",tuple(runs)),
                exact_reference_runs=[list(s) for s in runs],review_order=1, review_tier="Invented",
                traversal_length_bp=sum(b-a for _,a,b,_ in runs),reference_run_occurrences=len(runs))


def constraint(cid, fs, kind="variant", count=2, transitions=1):
    return dict(constraint_id=cid,kind=kind,n_transitions=transitions,n_distinct_read_keys=count,
                matching_family_ids=None if fs is None else [f["family_id"] for f in fs],
                compatibility_status="Not_assessed" if fs is None else "Compared_explored_candidates")


def fit(fs,raw,rs,depth_fraction=1.,structural_fraction=1.):
    atoms=atom_inventory(raw,1.,{"chr8":100000})
    cols=family_columns(fs,atoms)
    ids=list(cols)
    oracle={f["family_id"]:(f["topology"],tuple(
        sum(c==a["chrom"] and lo<=a["start0"] and a["end0"]<=hi for c,lo,hi,_ in f["exact_reference_runs"])
        for a in atoms)) for f in fs}
    observed={r["constraint_id"]:None if r["matching_family_ids"] is None else set(r["matching_family_ids"]) for r in rs}
    result=fit_structural_layer(atoms,cols,ids,rs,depth_fraction=depth_fraction,structural_fraction=structural_fraction)
    audit_lp(atoms,oracle,ids,observed,result,depth_fraction,structural_fraction)
    return atoms,cols,result


def test_independent_compatibility_narrows_topology_and_deduplicates_constraints():
    a,b=[family([("chr8",0,1000,"+")],t) for t in ("circular","open")]
    rs=[constraint("a",[a]),constraint("b",[b]),constraint("duplicate",[a],"ordered_chain",count=300)]
    _,_,r=fit([a,b],[("chr8",0,1000,10000)],rs)
    assert r["summary"]["maximum_common_ceiling_fraction"]==pytest.approx(.5)
    assert r["summary"]["n_included_constraints"]==3
    assert r["summary"]["n_distinct_objective_profiles"]==2
    assert r["constraints"][0]["objective_profile_id"]==r["constraints"][2]["objective_profile_id"]
    for p in r["topology_ranges"]:
        assert p["depth_min_mass"]==pytest.approx(0)
        assert p["depth_max_mass"]==pytest.approx(10000)
        assert p["structural_min_mass"]==pytest.approx(5000)
        assert p["structural_max_mass"]==pytest.approx(5000)


def test_same_depth_structural_signature_preserves_member_ambiguity():
    fs=[family([("chr8",0,1000,"+"),("chr8",2000,3000,d)]) for d in ("+","-")]
    _,_,r=fit(fs,[("chr8",0,1000,10000),("chr8",2000,3000,6000)],[constraint("a",fs)])
    assert r["summary"]["maximum_common_ceiling_fraction"]==pytest.approx(1)
    assert len(r["groups"])==1
    assert r["groups"][0]["minimum_coefficient_sum"]==pytest.approx(6)
    assert all(f["minimum_coefficient"]==0 and f["maximum_coefficient"]==pytest.approx(6) for f in r["families"])


def test_multiplicity_caps_not_read_count_weights():
    f=family([("chr8",0,1000,"+"),("chr8",0,1000,"-")])
    _,_,r=fit([f],[("chr8",0,1000,10000)],[constraint("a",[f],count=200)])
    assert r["constraints"][0]["standalone_ceiling"]==pytest.approx(5)
    assert r["constraints"][0]["structural_minimum"]==pytest.approx(5)


def test_excluded_rows_are_not_negative_evidence():
    a=family([("chr8",0,1000,"+")])
    b=family([("chr8",1000,1010,"+")],"open")
    rs=[constraint("unknown",None,"ordered_chain"),constraint("unmatched",[]),
        constraint("short",[b]),constraint("zero",[a])]
    _,_,r=fit([a,b],[("chr8",0,1000,0),("chr8",1000,1010,100)],rs)
    assert r["summary"]["maximum_common_ceiling_fraction"] is None
    assert [v["status"] for v in r["constraints"]]==[
        "Compatibility_not_assessed","No_matching_explored_family","No_matching_assessed_family","Zero_or_numerically_small_ceiling"]
    assert all(v["structural_maximum"] is None for v in r["constraints"])


def test_cross_layer_and_invalid_fractions_rejected():
    a,b=[family([("chr8",0,1000,"+")],t) for t in ("circular","open")]
    atoms=atom_inventory([("chr8",0,1000,10000)],1.,{"chr8":100000})
    cols=family_columns([a,b],atoms)
    with pytest.raises(ValueError,match="cross-layer"):
        fit_structural_layer(atoms,cols,[a["family_id"]],[constraint("bad",[b])])
    with pytest.raises(ValueError,match="fractions"):
        fit_structural_layer(atoms,cols,list(cols),[],structural_fraction=.1)


def test_range_budget_retains_pooled_and_constraint_ranges(monkeypatch):
    monkeypatch.setattr("genomeloom.family_structural_dosage.MAX_RANGE_GROUPS",1)
    a,b=[family([("chr8",0,1000,"+")],t) for t in ("circular","open")]
    _,_,r=fit([a,b],[("chr8",0,1000,10000)],[constraint("a",[a]),constraint("b",[b])])
    assert r["summary"]["range_status"]=="Not_computed_group_budget"
    assert all(f["maximum_coefficient"] is None for f in r["families"])
    assert r["constraints"][0]["structural_minimum"]==pytest.approx(5)
    assert r["topology_ranges"][0]["structural_min_mass"]==pytest.approx(5000)


def test_multi_transition_chain_requires_exact_order():
    def seg(id,chrom,a,b):return dict(id=id,chrom=chrom,start0=a,end0=b)
    def edge(id,a,sa,b,sb,kind="variant"):
        return dict(id=id,a=dict(segment=a,side=sa),b=dict(segment=b,side=sb),kind=kind)
    g=dict(schema_version=1,sample="Invented",assembly="Synthetic",coordinate_system="0-based half-open",
        segments=[seg("A","chr1",0,1000),seg("B","chr1",1000,2000),seg("C","chr2",0,1000)],
        junctions=[edge("ref","A","R","B","L","reference"),edge("close","B","R","A","L"),
                   edge("AC","A","R","C","L"),edge("CB","C","R","B","L")],
        chains=[dict(id="read",segments=["A+","C+","B+"],junctions=["AC","CB"])])
    r=reconstruct_reference_runs(g,ReferenceRunLimits(3))
    lookup={s["id"]:s for s in g["segments"]}
    evidence=dict(graph=g,junction_evidence=[],chain_evidence=[
        dict(chain_id="read",segments=["A+","C+","B+"],junctions=["AC","CB"],n_transitions=2,n_distinct_read_keys=3)])
    for j in g["junctions"]:
        if j["kind"]!="variant":continue
        row=dict(junction_id=j["id"],kind="variant",n_distinct_read_keys=3)
        for side in ("a","b"):
            p=j[side];s=lookup[p["segment"]]
            row.update({side+"_segment":p["segment"],side+"_side":p["side"],
                        "boundary_"+side:[s["chrom"],s["start0"] if p["side"]=="L" else s["end0"],p["side"]]})
        evidence["junction_evidence"].append(row)
    ids,rows=structural_rows(r,evidence)
    oids,oracle=compatibility_oracle(r,rows)
    assert oids==set(ids)
    assert len(ids)==2
    assert len(oracle["chain:read"])==1
    assert oracle["chain:read"]==oracle["variant:AC"]==oracle["variant:CB"]
    assert len(oracle["variant:close"])==2
    bad=deepcopy(rows)
    bad[-1]["matching_family_ids"]=list(ids)
    with pytest.raises(ValueError,match="raw-token"):
        compatibility_oracle(r,bad)


def test_near_optimum_depth_and_structural_ranges():
    a,b=[family([("chr8",0,1000,"+")],t) for t in ("circular","open")]
    _,_,r=fit([a,b],[("chr8",0,1000,10000)],[constraint("a",[a]),constraint("b",[b])],
              depth_fraction=.99,structural_fraction=.9)
    assert r["summary"]["minimum_depth_mass"]==pytest.approx(9900)
    assert r["summary"]["minimum_common_ceiling_fraction"]==pytest.approx(.45)
    assert r["topology_ranges"][0]["structural_min_mass"]==pytest.approx(4500)
    assert r["topology_ranges"][0]["structural_max_mass"]==pytest.approx(5500)
