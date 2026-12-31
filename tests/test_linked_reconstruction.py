"""Actual indexed BAM/FASTA tests and independent earlier-protocol parity."""
from copy import deepcopy
from dataclasses import asdict
from pathlib import Path

import pytest

from genomeloom import linked_reconstruction as core
from genomeloom import linked_region_expansion as lr
from genomeloom import experimental_protocol as exp
from genomeloom.independent_simulation import write_json
from validation import validate_linked_reconstruction as cli
from validation import validate_experimental_protocol as old_baseline
from validation import validate_joint_overlap_ports as old_joint

from test_linked_region_expansion import fixture


def inputs(tmp_path, *, seeds=True):
    pysam=pytest.importorskip("pysam")
    source=tmp_path/"source";source.mkdir()
    bam,_,discovery=fixture(source,seeds=seeds)
    ref=tmp_path/"reference.fa"
    with ref.open("w") as f:
        for i in range(1,4):
            f.write(f">chr{i}\n")
            for _ in range(1000):f.write("A"*1000+"\n")
    pysam.faidx(str(ref))
    return bam,ref,core.hash_file(ref),discovery


def call(bam,ref,sha,d,**kw):
    args=dict(sample="fixture",assembly="Synthetic",reference=ref,reference_sha256=sha,
              variant="local",confirmed=True,discovery=d)
    args.update(kw)
    return core.reconstruct_linked_bam(bam,**args)


def test_integrated_actual_bam_matches_earlier_baselines_and_conditionals(tmp_path):
    bam,ref,sha,d=inputs(tmp_path)
    before=deepcopy(d);emitted={}
    result=call(bam,ref,sha,d,emit=lambda k,n,p:emitted.update({(k,n):deepcopy(p)}))
    assert d==before
    assert result["regions"]==[
        dict(chrom="chr1",start0=0,end0=300000),
        dict(chrom="chr2",start0=300000,end0=500000),
        dict(chrom="chr3",start0=400000,end0=600000)]
    assert result["physical_localisation"]=="Not_assessed"
    assert result["sequence_validation"]["compared_terminal_ends"]>0
    assert result["plans"][0]["plan"]["n_active_components"]>0
    assert any(s["id"].startswith("indel_0_A") for s in result["scenarios"])
    # Independent prior regional reconstruction and sequence audit. The original
    # development runner remains unchanged and is not imported by the new core.
    folder=tmp_path/"old";folder.mkdir()
    (folder/"aligned.bam").symlink_to(bam.resolve())
    baseline=tmp_path/"baseline";baseline.mkdir()
    joint=tmp_path/"joint";joint.mkdir()
    m=dict(sample="fixture",assembly="Synthetic",reference_sha256=sha,reads_sha256="fixture",
           n_reads=12,settings=asdict(core.SETTINGS),limits=asdict(core.LIMITS))
    old_baseline.build_baseline(folder,baseline,"fixture",m,emitted["discovery","effective"])
    old_joint.run_sample(tmp_path,baseline,joint,"fixture",
        dict(reference_sha256=sha,samples={"fixture":dict(reads_sha256="fixture",n_reads=12)}))
    for sid in ("strict_0","coherent_20"):
        expected=cli.load(baseline/(sid+".json"))
        assert cli.equal({k:emitted["scenario",sid][k] for k in ("evidence","report")},expected)
    earlier_audit=cli.load(joint/"audit_0.json")
    assert cli.equal(emitted["audit","indel_0"],earlier_audit)
    for row in cli.load(joint/"manifest.json")["scenarios"]:
        if row["budget"]!=0 or row["id"].endswith("no_admission"):continue
        assert row["status"]=="Searched"
        expected=cli.load(joint/(row["id"]+".json"))
        actual=emitted["scenario",row["id"]]
        assert cli.equal({k:actual[k] for k in ("evidence","report")},expected)
        assert cli.equal(actual["review"],exp.review_circular_candidates(
            expected["evidence"],expected["report"],confirmed=True))


def test_opt_in_and_reference_mismatch(tmp_path):
    bam,ref,sha,d=inputs(tmp_path)
    with pytest.raises(ValueError,match="Explicitly opt"):
        call(bam,ref,sha,d,confirmed=False)
    with pytest.raises(ValueError,match="SHA-256 mismatch"):
        call(bam,ref,"0"*64,d)
    with pytest.raises(ValueError,match="matching unexpanded"):
        call(bam,ref,sha,d,sample="wrong")
    Path(str(ref)+".fai").unlink()
    with pytest.raises(ValueError,match="Adjacent FASTA"):
        call(bam,ref,sha,d)


def test_live_no_seed_does_not_invent_graph(tmp_path):
    bam,ref,sha,_=inputs(tmp_path,seeds=False)
    out=tmp_path/"live"
    cli.run(bam,ref,sha,"fixture","Synthetic","local",out,True)
    result=cli.load(out/"manifest.json")
    assert result["status"]==core.EMPTY and result["strict_baseline"] is None
    assert result["methods"]["full"]["circle"]==[]
    assert result["scenarios"]==[] and result["plans"]==[]
    assert {r["kind"] for r in result["artifacts"]}=={"discovery"}
    for row in result["artifacts"]:
        assert core.hash_file(out/row["file"])==row["sha256"]
    with pytest.raises(ValueError,match="new output"):
        cli.run(bam,ref,sha,"fixture","Synthetic","local",out,True)


def test_conditional_plan_failure_is_explicit_and_never_promoted(tmp_path,monkeypatch):
    bam,ref,sha,d=inputs(tmp_path)
    def fail(*_):
        raise ValueError("fixture work limit")
    monkeypatch.setattr(core,"scenario_plan",fail)
    output=call(bam,ref,sha,d)
    assert output["status"]==core.INCOMPLETE
    assert output["methods"]["full"]["issues"]==["Conditional_planning_failed:fixture work limit"]
    assert [s["id"] for s in output["scenarios"]]==["coherent_20"]


def test_source_change_after_scenario_stops_publication(tmp_path):
    bam,ref,sha,d=inputs(tmp_path)
    def emit(kind,name,data):
        if kind=="scenario" and name=="coherent_20":
            with ref.open("a") as f:f.write("\n")
    with pytest.raises(ValueError,match="changed"):
        call(bam,ref,sha,d,emit=emit)


def test_inventory_withholds_graph_merging():
    inv=core.Inventory()
    key=(("chr1",10,20,"+"),)
    inv.all.add(key);inv.review.add(key)
    with pytest.raises(ValueError,match="Invalid review inventory"):
        inv.result()


def test_live_amplified_circle_candidate(tmp_path):
    pysam=pytest.importorskip("pysam")
    ref=tmp_path/"ref.fa";ref.write_text(">chr1\n"+"A"*1000000+"\n")
    pysam.faidx(str(ref))
    bam=tmp_path/"circle.bam"
    header={"HD":{"SO":"coordinate"},"SQ":[{"SN":"chr1","LN":1000000}]}
    def record(name,start,cigar,flag,length,sa=None):
        r=pysam.AlignedSegment();r.query_name=name;r.flag=flag;r.reference_id=0
        r.reference_start=start;r.mapping_quality=60;r.cigarstring=cigar;r.query_sequence="A"*length
        if sa is not None:r.set_tag("SA",sa)
        return r
    rows=[record(f"depth_{i}",199980,"150140M",0,150140) for i in range(4)]
    for i in range(2):
        rows.extend([record(f"split_{i}",350000,"100M100S",0,200,"chr1,200001,+,100H100M,60,0;"),
                     record(f"split_{i}",200000,"100H100M",2048,100,"chr1,350001,+,100M100S,60,0;")])
    with pysam.AlignmentFile(str(bam),"wb",header=header) as f:
        for r in sorted(rows,key=lambda a:a.reference_start):f.write(r)
    pysam.index(str(bam))
    out=tmp_path/"results"
    cli.run(bam,ref,core.hash_file(ref),"circle","Synthetic","local",out,True)
    result=cli.load(out/"manifest.json")
    assert result["status"]==core.COMPLETE
    assert result["methods"]["full"]["circle"]==[[["chr1",200000,350100,"+"]]]
    assert result["methods"]["ambiguity_aware"]["circle"]==result["methods"]["full"]["circle"]
    assert result["strict_baseline"]["circles"]==1
    assert result["reference"]["sha256"]==core.hash_file(ref)
    assert cli.load(out/"scenario_coherent_20.json")["report"]["n_circular_candidates"]==1


def test_replay_cli_batches_all_32_and_compares_inventories(tmp_path):
    import shutil
    from genomeloom.analysis_job import _stamp
    from validation import validate_linked_region_expansion as plan_cli
    bam,ref,sha,d=inputs(tmp_path,seeds=False)
    base=tmp_path/"panel";inputs_dir=base/"dataset/inputs"
    inputs_dir.mkdir(parents=True)
    shutil.copyfile(ref,inputs_dir/"reference.fa")
    shutil.copyfile(str(ref)+".fai",inputs_dir/"reference.fa.fai")
    ids=cli.SAMPLES
    input_manifest=dict(reference_sha256=sha,samples={s:{"reads_sha256":s,"n_reads":10} for s in ids})
    write_json(inputs_dir/"manifest.json",input_manifest)
    (base/"results/status").mkdir(parents=True)
    (base/"results/experimental/status").mkdir(parents=True)
    run=dict(input_manifest=input_manifest,input_manifest_sha256=core.hash_file(inputs_dir/"manifest.json"),
             protocol={"fixture":True})
    run_path=base/"results/run_manifest.json";write_json(run_path,run)
    run_sha=core.hash_file(run_path);rows=[];prior=[]
    for s in ids:
        folder=base/"results/original"/s;folder.mkdir(parents=True)
        p=folder/"aligned.bam"
        shutil.copyfile(bam,p);shutil.copyfile(str(bam)+".bai",str(p)+".bai")
        dd=deepcopy(d);dd["source"]["sample"]=s
        dd["source"]["input_stamps"]={"bam":_stamp(p),"bai":_stamp(str(p)+".bai")}
        baseline=base/"results/experimental/baseline"/s;baseline.mkdir(parents=True)
        write_json(baseline/"discovery.json",dd)
        m=dict(sample=s,assembly="Synthetic",reference_sha256=sha,
               discovery_sha256=core.hash_file(baseline/"discovery.json"),
               settings=asdict(core.SETTINGS),limits=asdict(core.LIMITS),**input_manifest["samples"][s])
        write_json(baseline/"manifest.json",m);mh=core.hash_file(baseline/"manifest.json")
        write_json(base/"results/status"/(s+".json"),dict(sample=s))
        write_json(base/"results/experimental/status"/(s+".json"),
                   dict(sample=s,baseline_status="Recorded",baseline_manifest_sha256=mh))
        variants={v:lr.expand_linked_regions(p,dd,variant=v,confirmed=True)["result"] for v in lr.METHODS}
        rows.append(dict(sample=s,original=[],branches=variants,manifest_sha256=mh,**input_manifest["samples"][s]))
        result=core.Inventory().result(empty=True)
        prior.append(dict(sample=s,alias_issues={"local":[]},**input_manifest["samples"][s],
                          methods={f"local_{k}":v for k,v in result.items()}))
    plan_path=base/"linked_region_plan_v1.json"
    write_json(plan_path,dict(policy=lr.POLICY,protocol=run["protocol"],input_manifest=input_manifest,
                             run_manifest_sha256=run_sha,samples=rows))
    plan_cli.replay_v3(base,plan_path,base/"integrated_linked_region_replay_v1.json",True)
    prior_path=base/"linked_fixture_review.json"
    write_json(prior_path,dict(identity=dict(plan_sha256=core.hash_file(plan_path),protocol=run["protocol"],
               run_manifest_sha256=run_sha,policy=lr.POLICY),input_manifest=input_manifest,samples=prior))
    out=base/"replay"
    cli.replay_v3(base,None,"local",out,1,True)
    assert len(list((out/"samples").glob("*.json")))==1
    assert not (out/"summary.json").exists()
    cli.replay_v3(base,None,"local",out,31,True)
    assert cli.load(out/"summary.json")["n_samples"]==32
    assert not (base/"dataset/truth").exists()
    # A modified saved receipt must not be accepted as a completed replay.
    p=out/"samples"/(ids[0]+".json")
    r=cli.load(p);r["counts"]["full"]["inventory_sha256"]="wrong";write_json(p,r)
    with pytest.raises(ValueError,match="Invalid saved comparison record"):
        cli.replay_v3(base,None,"local",out,1,True)
