"""Actual indexed BAM tests for the opt-in v3 linked-region planner."""
from copy import deepcopy
from dataclasses import asdict
import hashlib
import os

import pytest

from genomeloom import automatic_discovery as ad
from genomeloom import experimental_protocol as exp
from genomeloom import linked_region_expansion as lr
from genomeloom.analysis_job import _stamp
from genomeloom.bam_reconstruction import Region
from genomeloom.independent_simulation import write_json
from validation import validate_linked_region_expansion as cli
from validation import validate_targeted_link_audit as independent


def fixture(tmp_path, *, seeds=True):
    pysam=pytest.importorskip("pysam")
    lengths={"chr1":1000000,"chr2":1000000,"chr3":1000000}
    p=tmp_path/"fixture.bam"
    header={"HD":{"SO":"coordinate"},"SQ":[{"SN":c,"LN":n} for c,n in lengths.items()]}
    def record(name,chr_id,start,cigar,flag,sa,qlen,mapq=60):
        r=pysam.AlignedSegment();r.query_name=name;r.flag=flag;r.reference_id=chr_id;r.reference_start=start
        r.mapping_quality=mapq;r.cigarstring=cigar;r.query_sequence="A"*qlen;r.set_tag("SA",sa)
        return r
    rows=[]
    for i in (0,1):
        rows += [
          record(f"strict{i}",0,200000,"100M100S",0,"chr2,400001,+,100H100M,60,0;",200),
          record(f"strict{i}",1,400000,"100H100M",2048,"chr1,200001,+,100M100S,60,0;",100),
          record(f"local{i}",1,410000,"110M90S",0,"chr3,500001,+,100H100M,60,0;",200),
          record(f"local{i}",2,500000,"100H100M",2048,"chr2,410001,+,110M90S,60,0;",100)]
    # Singleton, missing actual partner and low-MAPQ partners must not create
    # a recurrent region proposal. The SA-only target is deliberately absent.
    rows += [record("single",0,200000,"100M100S",0,"chr3,800001,+,100H100M,60,0;",200),
             record("single",2,800000,"100H100M",2048,"chr1,200001,+,100M100S,60,0;",100)]
    for i in (0,1):
        rows += [record(f"missing{i}",0,200000,"100M100S",0,"chr3,900001,+,100H100M,60,0;",200),
                 record(f"low{i}",0,200000,"100M100S",0,"chr3,700001,+,100H100M,10,0;",200),
                 record(f"low{i}",2,700000,"100H100M",2048,"chr1,200001,+,100M100S,60,0;",100,10)]
    with pysam.AlignmentFile(str(p),"wb",header=header) as f:
        for r in sorted(rows,key=lambda r:(r.reference_id,r.reference_start)):f.write(r)
    pysam.index(str(p))
    with pysam.AlignmentFile(str(p),"rb") as f:h=hashlib.sha256(str(f.header).encode()).hexdigest()
    text="".join(f"{c}\t{s}\t{min(s+100000,n)}\t{1000000 if seeds and c=='chr1' and s==100000 else 100000}\n"
                 for c,n in lengths.items() for s in range(0,n,100000))
    original=ad.discovery_from_depths(text,lengths)
    original["source"]=dict(sample="fixture",assembly="Synthetic",bam_header_sha256=h,
                            input_stamps={"bam":_stamp(p),"bai":_stamp(str(p)+".bai")})
    return p,original,exp.replan_discovery(original,confirmed=True)


def test_live_strict_local_rounds_and_no_graph_changes(tmp_path):
    bam,original,d=fixture(tmp_path)
    before=deepcopy(d)
    s=lr.expand_linked_regions(bam,d,variant="strict",confirmed=True)
    l=lr.expand_linked_regions(bam,d,variant="local",confirmed=True)
    assert d==before
    assert s["original_regions"]==l["original_regions"]==[dict(chrom="chr1",start0=0,end0=300000)]
    assert [r["chrom"] for r in s["result"]["regions"]]==["chr1","chr2"]
    assert [r["chrom"] for r in l["result"]["regions"]]==["chr1","chr2","chr3"]
    assert l["result"]["regions"][2]==dict(chrom="chr3",start0=400000,end0=600000)
    assert len(l["result"]["rounds"])==2
    assert any(r["status"]=="Below_recurrent_support" for r in l["result"]["rounds"][0]["decisions"])
    assert l["result"]["rounds"][0]["diagnostics"]["lookup_outcomes"]["no_actual_record_found_at_requested_start"]==2
    assert not any(r["start0"]>=700000 for r in l["result"]["regions"])
    for r in (s,l):
        a=lr.linked_discovery_plan(d,r)
        assert a["method"]==lr.METHOD and a["original_depth_method"]==d["method"]
        assert a["plan"]["original_depth_plan"]==d["plan"]
        assert a["plan"]["regions"]==r["result"]["regions"]
        assert a["source"]==d["source"]
    assert original["plan"]["regions"]==[]  # unchanged production cutoff
    assert d==before


def test_metadata_lookup_parity_with_independent_targeted_audit(tmp_path):
    pysam=pytest.importorskip("pysam")
    bam,_,d=fixture(tmp_path)
    regions=[Region(**r) for r in d["plan"]["regions"]]
    with pysam.AlignmentFile(str(bam),"rb",require_index=True) as f:
        raw,n,skipped=lr.collect_raw(f,regions,lr.SETTINGS)
        ref,rn,rs=independent.collect_raw(f,regions,lr.SETTINGS)
        assert (n,skipped)==(rn,rs) and set(raw)==set(ref)
        # Separate dataclasses: compare their full metadata, not object identity.
        assert {k:{str(asdict(r)) for r in v} for k,v in raw.items()}=={
            k:{str(asdict(r)) for r in v} for k,v in ref.items()}
        a={k:v for k,v in raw.items() if any(not lr.raw_reasons(r,lr.SETTINGS) and lr.overlaps(regions,r.locus) for r in v)}
        b={k:v for k,v in ref.items() if any(not independent.raw_reasons(r,lr.SETTINGS) and independent.overlaps(regions,r.locus) for r in v)}
        expanded,lookups,diag=lr.recover_partners(f,a,regions)
        other,ol,od=independent.recover_partners(f,b,regions)
        assert diag==od and sorted(lookups)==sorted(ol)
        assert {k:{str(asdict(r)) for r in v} for k,v in expanded.items()}=={
            k:{str(asdict(r)) for r in v} for k,v in other.items()}


def test_opt_in_and_discovery_source_integrity(tmp_path):
    bam,_,d=fixture(tmp_path)
    with pytest.raises(ValueError,match="Explicitly opt"):
        lr.expand_linked_regions(bam,d,variant="local")
    with pytest.raises(ValueError,match="Choose strict or local"):
        lr.expand_linked_regions(bam,d,variant="invalid",confirmed=True)
    bad=deepcopy(d);bad["plan"]["regions"][0]["end0"]+=1
    with pytest.raises(ValueError,match="did not replay"):
        lr.expand_linked_regions(bam,bad,variant="local",confirmed=True)
    bad=deepcopy(d);bad["source"]["bam_header_sha256"]="wrong"
    with pytest.raises(ValueError,match="header differs"):
        lr.expand_linked_regions(bam,bad,variant="local",confirmed=True)
    idx=tmp_path/"fixture.bam.bai";st=idx.stat()
    os.utime(idx,ns=(st.st_atime_ns,st.st_mtime_ns+1000000000))
    with pytest.raises(ValueError,match="snapshot changed"):
        lr.expand_linked_regions(bam,d,variant="local",confirmed=True)


def test_region_count_span_and_distinct_key_bounds():
    lengths={f"chr{i}":1000000 for i in range(1,10)}
    initial=[Region(f"chr{i}",100000,200000) for i in range(1,9)]
    pair=(("chr1",150000,"R"),("chr9",500000,"L"))
    regions,decisions=lr.plan_round(initial,lengths,{pair:{("","R1"),("","R2")}}, {})
    assert regions==initial and decisions[0]["status"]=="Region_count_bound"
    p1=(("chr1",150000,"R"),("chr2",500000,"L"))
    p2=(("chr1",150001,"R"),("chr2",500001,"L"))
    r,d=lr.plan_round(initial[:1],lengths,{p1:{("","R1")},p2:{("","R1")}}, {})
    assert r==initial[:1] and d[0]["distinct_read_keys"]==1 and d[0]["status"]=="Below_recurrent_support"
    r,d=lr.plan_round(initial[:1],lengths,{p1:{("","R1")},p2:{("","R2")}}, {})
    assert d[0]["distinct_read_keys"]==2 and d[0]["status"]=="Selected"
    assert r[1].chrom=="chr2"
    big=[Region(f"chr{i}",0,1000000) for i in range(1,6)]
    r,d=lr.plan_round(big,lengths,{(("chr1",1000,"R"),("chr9",500000,"L")):{("","R1"),("","R2")}}, {})
    assert r==big and d[0]["status"]=="Combined_span_bound"


def test_empty_discovery_and_failure_bound(tmp_path,monkeypatch):
    bam,_,d=fixture(tmp_path,seeds=False)
    r=lr.expand_linked_regions(bam,d,variant="local",confirmed=True)
    assert r["result"]==dict(status="Not_searched_no_discovery_regions",regions=[],rounds=[])
    # Live separate fixture in a different path for the lookup cap.
    other=tmp_path/"positive";other.mkdir()
    bam,_,d=fixture(other)
    monkeypatch.setattr(lr,"MAX_LOOKUPS",0)
    with pytest.raises(ValueError,match="lookup interval count"):
        lr.expand_linked_regions(bam,d,variant="local",confirmed=True)


def test_plan_cli_saved_effective_scope(tmp_path):
    bam,_,d=fixture(tmp_path)
    inp=tmp_path/"discovery.json";out=tmp_path/"linked.json";write_json(inp,d)
    cli.plan(bam,inp,"local",out,True)
    result=cli.load(out)
    assert result["effective_discovery"]["plan"]["regions"]==result["expansion"]["result"]["regions"]
    assert result["effective_discovery"]["linked_region_expansion"]==result["expansion"]
    assert cli.load(inp)==d
    with pytest.raises(ValueError,match="new output file"):
        cli.plan(bam,inp,"local",out,True)


def test_live_discovery_wrapper_opt_in_and_explicit_empty_scope(tmp_path):
    bam,_,_=fixture(tmp_path)
    with pytest.raises(ValueError,match="Explicitly opt"):
        lr.discover_linked_bam(bam,sample="fixture",assembly="Synthetic",
                              depth_policy="experimental_v1",variant="local")
    with pytest.raises(ValueError,match="Choose original"):
        lr.discover_linked_bam(bam,sample="fixture",assembly="Synthetic",
                              depth_policy="invalid",variant="local",confirmed=True)
    out=tmp_path/"live.json"
    cli.discover(bam,"fixture","Synthetic","experimental_v1","local",out,True)
    result=cli.load(out)
    # This fixture has very sparse aligned bases. No independent depth seed
    # should be invented from the split records alone.
    assert result["depth_discovery"]["plan"]["regions"]==[]
    assert result["expansion"]["result"]["status"]=="Not_searched_no_discovery_regions"
    assert result["effective_discovery"]["plan"]["regions"]==[]


def test_full_replay_cli_inventory_and_changed_saved_branch(tmp_path):
    """Exercise all 64 branches in an invented v3-shaped directory, without truth."""
    import shutil
    from genomeloom.independent_simulation import sha256
    source=tmp_path/"source";source.mkdir()
    bam,_,discovery=fixture(source)
    base=tmp_path/"panel";inputs=base/"dataset/inputs"
    inputs.mkdir(parents=True)
    ref=inputs/"reference.fa";ref.write_text(">fixture\nA\n")
    ids=[f"GL-V3-{i:03d}" for i in range(1,33)]
    manifest=dict(reference_sha256=sha256(ref),samples={s:{"read_sha256":s} for s in ids})
    write_json(inputs/"manifest.json",manifest)
    run=dict(protocol={"fixture":True},input_manifest=manifest,
             input_manifest_sha256=sha256(inputs/"manifest.json"))
    (base/"results").mkdir()
    run_path=base/"results/run_manifest.json";write_json(run_path,run)
    (base/"results/status").mkdir()
    (base/"results/experimental/status").mkdir(parents=True)
    saved=[]
    for s in ids:
        folder=base/"results/original"/s;folder.mkdir(parents=True)
        p=folder/"aligned.bam"
        shutil.copyfile(bam,p);shutil.copyfile(str(bam)+".bai",str(p)+".bai")
        d=deepcopy(discovery);d["source"]["sample"]=s
        d["source"]["input_stamps"]={"bam":_stamp(p),"bai":_stamp(str(p)+".bai")}
        baseline=base/"results/experimental/baseline"/s;baseline.mkdir(parents=True)
        write_json(baseline/"discovery.json",d)
        bm=dict(sample=s,discovery_sha256=sha256(baseline/"discovery.json"),
                reference_sha256=manifest["reference_sha256"],settings=asdict(lr.SETTINGS),
                **manifest["samples"][s])
        write_json(baseline/"manifest.json",bm)
        mh=sha256(baseline/"manifest.json")
        write_json(base/"results/status"/(s+".json"),dict(sample=s))
        write_json(base/"results/experimental/status"/(s+".json"),
                   dict(sample=s,baseline_status="Recorded",baseline_manifest_sha256=mh))
        variants={v:lr.expand_linked_regions(p,d,variant=v,confirmed=True)["result"] for v in lr.METHODS}
        saved.append(dict(sample=s,original=d["plan"]["regions"],branches=variants,
                          manifest_sha256=mh,**manifest["samples"][s]))
    plan=base/"saved.json"
    write_json(plan,dict(policy=lr.POLICY,protocol=run["protocol"],input_manifest=manifest,
                         run_manifest_sha256=sha256(run_path),samples=saved))
    out=base/"replayed.json"
    cli.replay_v3(base,plan,out,True)
    result=cli.load(out)
    assert result["n_branch_replays"]==64
    assert not (base/"dataset/truth").exists()
    tampered=cli.load(plan)
    tampered["samples"][0]["branches"]["strict"]["rounds"][0]["diagnostics"]["focused_read_keys"]+=1
    bad=base/"tampered.json";write_json(bad,tampered)
    with pytest.raises(ValueError,match="integrated region planning differs"):
        cli.replay_v3(base,bad,base/"bad_replay.json",True)
    assert not (base/"bad_replay.json").exists()
