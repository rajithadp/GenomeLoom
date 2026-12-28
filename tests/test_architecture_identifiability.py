"""Exact structural aliases preserve multiplicities and distinguish chain unions."""
from collections import Counter
from copy import deepcopy
from itertools import combinations, product

import pytest

import genomeloom.architecture_identifiability as module
from genomeloom.architecture_identifiability import circular_aliases
from genomeloom.reference_run_search import reconstruct_reference_runs, ReferenceRunLimits
from validation.validate_architecture_identifiability import validate, independent_witness_audit
from validation.validate_joint_overlap_ports import run
from test_joint_overlap_ports import fixture_baseline


def fixture(multi=False, chain=True):
    # A includes a reference edge A1->A2; B has its own variant loop.
    edges = [("ref","A1","A2","reference"),("AB","A2","B","variant"),
             ("BA","B","A1","variant"),("BB","B","B","variant")]
    graph = dict(schema_version=1,sample="fixture",assembly="Synthetic",
                 coordinate_system="0-based half-open",
                 segments=[dict(id="A1",chrom="chr1",start0=0,end0=100),
                           dict(id="A2",chrom="chr1",start0=100,end0=200),
                           dict(id="B",chrom="chr2",start0=0,end0=100)],
                 junctions=[dict(id=j,a=dict(segment=a,side="R"),b=dict(segment=b,side="L"),kind=k)
                            for j,a,b,k in edges],chains=[])
    if chain:
        paths=[("C1",["A2","B"],["AB"]),("C2",["B","A1"],["BA"]),
               ("C3",["B","B"],["BB"])]
        if multi:
            paths.append(("C4",["A2","B","B"],["AB","BB"]))
        graph["chains"]=[dict(id=i,segments=[s+"+" for s in ss],junctions=js)
                         for i,ss,js in paths]
    ev=dict(graph=graph,regions=[dict(chrom="chr1",start0=0,end0=200),
                                 dict(chrom="chr2",start0=0,end0=100)],
            chain_evidence=[dict(chain_id=c["id"],segments=c["segments"],junctions=c["junctions"],
                                 n_transitions=len(c["junctions"]),n_distinct_read_keys=3)
                            for c in graph["chains"]])
    return ev,reconstruct_reference_runs(graph,ReferenceRunLimits(6,3,300,100000),regions=ev["regions"])


def witness(report):
    by_vec={tuple(c["segment_multiplicities"].get(s,0) for s in ("A1","A2","B")):c["id"]
            for c in report["circular_candidates"]}
    return by_vec[(1,1,2)], {by_vec[(1,1,1)], by_vec[(0,0,1)]}


@pytest.mark.parametrize("multi",[False,True])
def test_additive_relation_and_chain_distinction(multi):
    ev,report=fixture(multi)
    r=circular_aliases(ev,report)
    independent_witness_audit(r,report)
    target,components=witness(report)
    found=[x for x in r["relations"] if x["target_id"]==target and
           {p["candidate_id"] for p in x["components"]}==components]
    hit,=found
    assert hit["kind"]=="Two_component_sum"
    assert all(p["coefficient"]==1 for p in hit["components"])
    assert "ref" in r["junction_ids"]
    assert hit["target_only_chain_ids"]==(["C4"] if multi else [])
    assert hit["component_only_chain_ids"]==[]
    assert hit["chain_status"]==("Different_reported_chain_compatibility_union" if multi else
                                 "Same_reported_chain_compatibility_union")
    # Independent exhaustive tiny oracle uses fragment Counters rather than
    # looking up vector sums; verify no omitted or invented witnesses.
    cs=report["circular_candidates"]
    def bag(c):
        return Counter((kind,f[field]) for f in c["fragments"] for kind,field in
                       (("segment","segment_id"),("junction","outgoing_junction")))
    expected=set()
    for t in cs:
        others=[c for c in cs if c["id"]!=t["id"]]
        for n in (1,2):
            for parts in combinations(others,n):
                for ks in product(range(1,4),repeat=n):
                    if n==1 and ks==(1,) and t["id"]<parts[0]["id"]:
                        continue
                    rhs=Counter()
                    for c,k in zip(parts,ks):
                        for _ in range(k):
                            rhs.update(bag(c))
                    if bag(t)==rhs:
                        expected.add((t["id"],tuple(sorted((c["id"],k) for c,k in zip(parts,ks)))))
    actual={(x["target_id"],tuple(sorted((p["candidate_id"],p["coefficient"])
                                         for p in x["components"]))) for x in r["relations"]}
    assert r["status"]=="Complete_within_declared_audit_bounds"
    assert actual==expected


def test_no_chains_work_bound_and_tamper(monkeypatch):
    ev,report=fixture(chain=False)
    r=circular_aliases(ev,report)
    assert r["relations"] and all(x["chain_status"]=="Not_supplied" for x in r["relations"])
    assert all(x["target_only_chain_ids"] is None for x in r["relations"])
    corrupt=deepcopy(r)
    corrupt["relations"][0]["components"][0]["coefficient"]+=1
    with pytest.raises(ValueError):
        independent_witness_audit(corrupt,report)
    monkeypatch.setattr(module,"MAX_OPERATIONS",1)
    limited=circular_aliases(ev,report)
    assert limited["status"]=="Not_assessed_work_limit" and not limited["relations"]


def test_relation_cap_and_truncated_search(monkeypatch):
    ev,report=fixture()
    monkeypatch.setattr(module,"MAX_RELATIONS",1)
    r=circular_aliases(ev,report)
    assert r["status"]=="Truncated_relation_limit" and len(r["relations"])==1
    small=reconstruct_reference_runs(ev["graph"],ReferenceRunLimits(6,3,1,100000),
                                      regions=ev["regions"])
    assert circular_aliases(ev,small)["circular_search_status"]=="Truncated"


def test_saved_panel_replay(tmp_path):
    inputs,baseline,_,_=fixture_baseline(tmp_path)
    source=tmp_path/"joint"
    run(inputs,baseline,source)
    out=tmp_path/"aliases"
    rows=validate(source,out)
    assert any(r["audit_status"]=="Not_searched_no_discovery_regions" for r in rows)
    assert any(r.get("candidates")==0 for r in rows)
    assert (out/"summary.tsv").is_file() and (out/"relations.tsv").is_file()
    assert (out/"fixture"/"coherent_20.json").is_file()
    p=source/"fixture"/"coherent_20.json"
    p.write_text(p.read_text()+" ")
    with pytest.raises(ValueError,match="digest differs"):
        validate(source,tmp_path/"bad")
    assert not (tmp_path/"bad").exists()
