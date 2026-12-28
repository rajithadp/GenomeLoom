"""Experimental combined support, exact replay and truth-separated tests."""
from dataclasses import asdict,replace
import json
from pathlib import Path
import shutil
import pytest

from genomeloom.bam_reconstruction import (
    _entry,_exit,_pair,build_graph_from_records,read_bam_evidence_records,
)
from genomeloom.overlap_evidence import _move_inward
from genomeloom.independent_simulation import SCENARIOS,sha256,write_json
from genomeloom.reference_run_search import reconstruct_reference_runs
from validation.validate_joint_overlap_ports import (
    run,evaluate,check_joint_projection,LIMITS,equal,
)
from test_terminal_anchor_evidence import S,REGIONS,records,make_fixture


def test_projected_strict_and_recovered_read_unions():
    a=("chr6",1000,"+","192M1D8M300S",60)
    b=("chr16",2000,"-","102S193M1I6M198S",60)
    strict=records((("chr6",1000,"+","198M302S",60),b))
    recovered=records((a,b))
    raw=[]
    for name,group in (("s1",strict),("s2",strict),("r1",recovered),("r2",recovered),("r3",recovered)):
        raw.extend(replace(r,read_key=("rg",name)) for r in group)
    target=_pair(_move_inward(_exit(recovered[0].alignment),1),
                 _move_inward(_entry(recovered[1].alignment),1))
    old=_pair(_exit(strict[0].alignment),_entry(strict[1].alignment))
    assert old!=target
    args=dict(sample="fixture",assembly="Synthetic",settings=S)
    baseline=build_graph_from_records(raw,REGIONS,**args)
    ordinary=build_graph_from_records(raw,REGIONS,**args,_experimental_port_tolerance=20)
    chosen={("rg",n):target for n in ("r1","r2","r3")}
    joint=build_graph_from_records(raw,REGIONS,**args,_experimental_port_tolerance=20,
                                   _experimental_recovered=chosen)
    check_joint_projection(joint,{old:{("rg","s1"),("rg","s2")}},chosen,2)
    variants=[j for j in joint["junction_evidence"] if j["kind"]=="variant"]
    assert len(variants)==1
    assert (variants[0]["n_original_strict_read_keys"],variants[0]["n_experimental_recovered_read_keys"],
            variants[0]["n_distinct_read_keys"])==(2,3,5)
    row,=joint["coherent_port_projection"]["projected_pairs"]
    assert row["present_in_conditional_input"] and not row["observed_exact_pair"]
    assert row["n_conditional_input_pairs"]==2
    assert sum(c["n_distinct_read_keys"] for c in joint["chain_evidence"])==5
    assert all(c["n_transitions"]==1 for c in joint["chain_evidence"])
    assert equal(joint,json.loads(json.dumps(joint)))
    assert baseline==build_graph_from_records(raw,REGIONS,**args)
    assert ordinary==build_graph_from_records(raw,REGIONS,**args,_experimental_port_tolerance=20)
    # No selected single read may piggyback on a nearby strict accepted pair.
    with pytest.raises(ValueError,match="below original union support"):
        build_graph_from_records(raw,REGIONS,**args,_experimental_port_tolerance=20,
                                 _experimental_recovered={("rg","r1"):target})
    with pytest.raises(ValueError,match="exact mode"):
        build_graph_from_records(raw,REGIONS,**dict(args,settings=replace(S,breakpoint_tolerance_bp=20)),
                                 _experimental_port_tolerance=20,_experimental_recovered=chosen)


def fixture_baseline(tmp_path):
    bam,_,_,fasta=make_fixture(tmp_path)
    inputs=tmp_path/"inputs";inputs.mkdir()
    shutil.copy(fasta,inputs/"reference.fa")
    baseline=tmp_path/"baseline";baseline.mkdir()
    p=baseline/"fixture";p.mkdir()
    local=p/"aligned.bam"
    shutil.copy(bam,local)
    shutil.copy(str(bam)+".bai",str(local)+".bai")
    refsha=sha256(inputs/"reference.fa")
    meta=dict(reads_sha256="fixture",n_reads=5)
    samples={"fixture":meta,"negative":dict(reads_sha256="negative",n_reads=1)}
    write_json(inputs/"manifest.json",dict(schema_version=1,assembly="Synthetic",
               reference_sha256=refsha,samples=samples))
    raw,regions,prov=read_bam_evidence_records(local,REGIONS,confirmed=True,settings=S)
    args=dict(sample="fixture",assembly="Synthetic",settings=S,**prov)
    scenarios={}
    for name,tol in (("strict_0",0),("coherent_20",20)):
        ev=build_graph_from_records(raw,regions,**args,_experimental_port_tolerance=tol)
        report=reconstruct_reference_runs(ev["graph"],LIMITS,regions=ev["regions"])
        write_json(p/(name+".json"),dict(evidence=ev,report=report))
        scenarios[name]=dict(status="Searched",sha256=sha256(p/(name+".json")))
    write_json(p/"discovery.json",dict(plan=dict(regions=[asdict(r) for r in regions])))
    common=dict(schema_version=1,assembly="Synthetic",reference_sha256=refsha,
                limits=asdict(LIMITS),settings=asdict(S))
    write_json(p/"manifest.json",dict(sample="fixture",**meta,**common,
               discovery_sha256=sha256(p/"discovery.json"),scenarios=scenarios))
    n=baseline/"negative";n.mkdir()
    write_json(n/"discovery.json",dict(plan=dict(regions=[])))
    write_json(n/"manifest.json",dict(sample="negative",**samples["negative"],**common,
        discovery_sha256=sha256(n/"discovery.json"),
        scenarios={s:dict(status="Not_searched_no_discovery_regions") for s in SCENARIOS}))
    return inputs,baseline,refsha,samples


def test_truth_separated_live_scenario_run_and_scoring(tmp_path):
    inputs,baseline,refsha,samples=fixture_baseline(tmp_path)
    out=tmp_path/"joint"
    # No truth files at all during run.
    run(inputs,baseline,out)
    m=json.loads((out/"fixture/manifest.json").read_text())
    assert m["plans"] and all(s["status"]=="Searched" for s in m["scenarios"]),m["scenarios"]
    assert any(s["design"]!="original_coherent_baseline" and s["selection"] for s in m["scenarios"])
    assert json.loads((out/"negative/manifest.json").read_text())["status"]=="Not_searched_no_discovery_regions"
    truth=tmp_path/"truth";truth.mkdir()
    for sample in samples:
        write_json(truth/(sample+".json"),dict(sample=sample,assembly="Synthetic",schema_version=1,
            reference_sha256=refsha,**samples[sample],
            molecules=[dict(id="T1",circular=False,fragments=[["chr6",1000,1200,"+"],
                          ["chr16",2000,2198,"-"]])] if sample=="fixture" else []))
    evaluation=tmp_path/"evaluation"
    evaluate(truth,out,evaluation)
    z=json.loads((evaluation/"evaluation.json").read_text())
    assert len(z["rows"])==2*(len(m["scenarios"])+1)
    assert any(r["sample"]=="fixture" and r["junction_matched"]==1 for r in z["rows"])
    assert all(r["circle_predicted"]==0 for r in z["rows"] if r["sample"]=="negative")
    assert "private_" not in (out/"fixture/audit_2.json").read_text()
    with pytest.raises(ValueError,match="Choose new output"):
        run(inputs,baseline,out)
    # Fail closed when a saved scenario changes.
    p=out/"fixture/coherent_20.json"
    p.write_text(p.read_text()+" ")
    with pytest.raises(ValueError,match="Scenario bytes differ"):
        evaluate(truth,out,tmp_path/"bad")
