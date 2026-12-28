"""Opt-in discovery and directed same-chain ambiguity retention."""
from copy import deepcopy
from dataclasses import asdict

import pytest
from genomeloom import automatic_discovery as ad
from genomeloom.experimental_protocol import replan_discovery, review_circular_candidates, policy
from genomeloom.reference_run_search import reconstruct_reference_runs, ReferenceRunLimits
from genomeloom.independent_simulation import sha256, write_json
from genomeloom.bam_reconstruction import EvidenceSettings
from validation import run_independent_simulation as base
from validation.validate_experimental_protocol import run, replay, evaluate
from validation.validate_local_profile_fit import independent_fit_audit
from validation.validate_architecture_identifiability import independent_witness_audit
from test_architecture_identifiability import fixture, witness
from test_automatic_discovery import _bam, _table


def test_discovery_replay_is_opt_in_and_does_not_change_defaults():
    lengths = {"chr1": 500000}
    d = ad.discovery_from_depths(_table(lengths,[500000,500000,1800000,500000,500000]),lengths)
    original=deepcopy(d)
    assert d["plan"]["regions"] == []
    with pytest.raises(ValueError,match="opt into"):
        replan_discovery(d)
    r=replan_discovery(d,confirmed=True)
    assert r["threshold"] == 15 and r["plan"]["regions"] == [dict(chrom="chr1",start0=100000,end0=400000)]
    assert r["experimental_policy"] == policy()
    assert r["settings"]["relative_threshold"] == 3 and r["settings"]["min_region_bp"] == 100000
    assert r["depth_windows"] == original["depth_windows"] and d == original
    assert ad.rank_regions(d["depth_windows"])[2] == []
    assert ad.FOLD_THRESHOLD == 5 and ad.MIN_REGION_BP == 200000
    for kwargs in (dict(relative_threshold=float("nan")),dict(relative_threshold=-1),dict(min_region_bp=0),dict(min_region_bp=True)):
        with pytest.raises(ValueError,match="Invalid experimental"):
            ad.rank_regions(d["depth_windows"],**kwargs)


def test_replan_rejects_tampering():
    lengths={"chr1":500000}
    d=ad.discovery_from_depths(_table(lengths,[500000]*5),lengths)
    for key in ("threshold","plan","settings"):
        bad=deepcopy(d);bad[key]=None
        with pytest.raises(ValueError,match="replay exactly"):
            replan_discovery(bad,confirmed=True)
    bad=deepcopy(d);bad["depth_windows"].append(bad["depth_windows"][0])
    with pytest.raises(ValueError,match="duplicate"):
        replan_discovery(bad,confirmed=True)


def sized_fixture(multi):
    ev,_=fixture(multi)
    for s in ev["graph"]["segments"]:
        s["start0"]*=1000;s["end0"]*=1000
    for r in ev["regions"]:
        r["start0"]*=1000;r["end0"]*=1000
    report=reconstruct_reference_runs(ev["graph"],ReferenceRunLimits(6,3,300,100000),regions=ev["regions"])
    target,components=witness(report)
    c=next(c for c in report["circular_candidates"] if c["id"]==target)
    ev["segment_depth"]=[]
    for s in ev["graph"]["segments"]:
        n=c["segment_multiplicities"].get(s["id"],0)*10
        ev["segment_depth"].append(dict(segment_id=s["id"],chrom=s["chrom"],start0=s["start0"],end0=s["end0"],
            mean_matched_alignment_depth=n,matched_alignment_bases=n*(s["end0"]-s["start0"]),n_distinct_read_keys=n))
    ev["junction_evidence"]=[dict(junction_id=j["id"],kind=j["kind"],n_distinct_read_keys=3) for j in ev["graph"]["junctions"]]
    return ev,report,target,components


@pytest.mark.parametrize("multi",[False,True])
def test_review_expands_only_same_chain_witnesses(multi):
    ev,report,target,components=sized_fixture(multi)
    original=deepcopy((ev,report))
    with pytest.raises(ValueError,match="opt into"):
        review_circular_candidates(ev,report)
    r=review_circular_candidates(ev,report,confirmed=True)
    independent_fit_audit(r["fit"]);independent_witness_audit(r["alias_audit"],report)
    assert target in r["rank1_ids"]
    if not multi:
        assert components <= set(r["ambiguity_aware_ids"])
    else:
        assert not (components & set(r["ambiguity_aware_ids"]))
    expected=set(r["original_review_ids"])
    for _ in range(len(r["all_candidate_ids"])):
        expected.update(c["candidate_id"] for x in r["alias_audit"]["relations"]
                        if x["target_id"] in expected and x["chain_status"]=="Same_reported_chain_compatibility_union"
                        for c in x["components"])
    assert set(r["ambiguity_aware_ids"])==expected
    assert all(x["chain_status"]=="Same_reported_chain_compatibility_union" for x in r["retained_alias_witnesses"])
    assert (ev,report)==original


def test_live_opt_in_replay_and_separate_evaluation(tmp_path):
    source=tmp_path/"original"/"fixture";source.mkdir(parents=True)
    bam=_bam(source/"aligned.bam",closure=True)
    inp=tmp_path/"inputs";inp.mkdir()
    ref=inp/"reference.fa"
    ref.write_text(">chr1\n"+"A"*500000+"\n>chr8\n"+"A"*500000+"\n")
    meta=dict(reads_sha256="invented",n_reads=13)
    refsha=sha256(ref)
    write_json(inp/"manifest.json",dict(schema_version=1,assembly="Synthetic",reference_sha256=refsha,samples={"fixture":meta}))
    d=ad.discover_bam(bam,sample="fixture",assembly="Synthetic",confirmed=True)
    write_json(source/"discovery.json",d)
    write_json(source/"manifest.json",dict(schema_version=1,assembly="Synthetic",sample="fixture",reference_sha256=refsha,**meta,
        limits=asdict(base.LIMITS),settings=asdict(EvidenceSettings()),discovery_sha256=sha256(source/"discovery.json"),scenarios={}))
    out=tmp_path/"out";reviews=tmp_path/"reviews"
    run(inp, source.parent, out, 1)
    state=base.load(out/"status/fixture.json")
    assert state["status"]=="Recorded",state
    assert (out/"baseline/fixture/aligned.bam").is_symlink()
    run(inp,source.parent,out,1)
    replay(source.parent,out,reviews)
    r,=base.load(reviews/"review.json")["samples"]
    assert r["all"] and r["ambiguity_aware"] and r["status"]=="Complete_within_declared_protocol"
    assert base.load(source/"discovery.json")==d
    truth=tmp_path/"truth";truth.mkdir()
    write_json(truth/"fixture.json",dict(sample="fixture",reference_sha256=refsha,**meta,
        molecules=[dict(id="T1",circular=True,fragments=[['chr8',100000,300000,'+']])]))
    evaluate(truth,reviews,tmp_path/"score.json")
    scores=base.load(tmp_path/"score.json")["scores"]
    assert scores[0]["stats"]["all"]["matched"]==1
    assert scores[0]["stats"]["ambiguity_aware"]["matched"]==1


def test_work_limited_aliases_do_not_remove_review_candidates(monkeypatch):
    import genomeloom.architecture_identifiability as alias
    ev,report,target,_=sized_fixture(False)
    monkeypatch.setattr(alias,"MAX_OPERATIONS",1)
    r=review_circular_candidates(ev,report,confirmed=True)
    assert r["alias_audit_status"]=="Not_assessed_work_limit"
    assert target in r["original_review_ids"]
    assert r["ambiguity_aware_ids"]==r["original_review_ids"]
    assert r["added_ids"]==[]


def test_no_discovery_and_failed_execution_remain_distinct(tmp_path):
    pysam=pytest.importorskip("pysam")
    source=tmp_path/"original"/"negative";source.mkdir(parents=True)
    bam=source/"aligned.bam"
    with pysam.AlignmentFile(str(bam),"wb",header={"HD":{"SO":"coordinate"},"SQ":[{"SN":"chr1","LN":300000}]}):
        pass
    pysam.index(str(bam))
    inp=tmp_path/"inputs";inp.mkdir();ref=inp/"reference.fa"
    ref.write_text(">chr1\n"+"A"*300000+"\n")
    meta=dict(reads_sha256="invented",n_reads=0);refsha=sha256(ref)
    write_json(inp/"manifest.json",dict(schema_version=1,assembly="Synthetic",reference_sha256=refsha,samples={"negative":meta}))
    d=ad.discover_bam(bam,sample="negative",assembly="Synthetic",confirmed=True)
    write_json(source/"discovery.json",d)
    write_json(source/"manifest.json",dict(schema_version=1,assembly="Synthetic",sample="negative",reference_sha256=refsha,**meta,
        limits=asdict(base.LIMITS),settings=asdict(EvidenceSettings()),discovery_sha256=sha256(source/"discovery.json"),scenarios={}))
    out=tmp_path/"out"
    run(inp,source.parent,out,1)
    statepath=out/"status/negative.json"
    state=base.load(statepath);assert state["status"]=="Recorded"
    reviews=tmp_path/"reviews";replay(source.parent,out,reviews)
    r,=base.load(reviews/"review.json")["samples"]
    assert r["status"]=="Not_searched_no_discovery_regions" and r["all"]==[]
    state.update(status="Failed",message="invented conditional failure")
    write_json(statepath,state)
    failed=tmp_path/"failed";replay(source.parent,out,failed)
    r,=base.load(failed/"review.json")["samples"]
    assert r["status"]=="No_usable_report" and r["issues"]==["Execution_failed:invented conditional failure"]
