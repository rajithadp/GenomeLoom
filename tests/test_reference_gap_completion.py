from pathlib import Path
from genomeloom import reference_gap_completion as g
import pytest
import copy
from genomeloom.bam_reconstruction import Region, read_bam_evidence_records

def rows(*pairs):
    return [dict(chrom="chr1",start0=a,end0=b) for a,b in pairs]

def test_gap_bounds():
    r=rows((100,200),(300,400),(100401,100500))
    assert g.gaps_for(r)==[("chr1",200,300)]
    assert g.gaps_for(None)==[]
    r += [dict(chrom="chr2",start0=100501,end0=100600)]
    assert len(g.gaps_for(r))==1

def test_admit_and_bridge():
    r=rows((100,200),(5200,5400),(5600,5800))
    gap=("chr1",200,5200)
    obs=[(str(i),True,((180,5220),)) for i in range(4)]
    a=g.gap_stats(gap,obs,1)
    assert a["admitted"] and a["mean_primary_depth"]==4
    p,status=g.proposed_regions(r,[a])
    assert status=="Admitted" and p==rows((100,5400),(5600,5800))

def test_duplicate_read_keys_do_not_inflate():
    obs=[("a",True,((80,1220),))]*10
    a=g.gap_stats(("chr1",100,1200),obs,1)
    assert a["mean_primary_depth"]==1
    assert a["cuts"][0]["distinct_read_keys"]==1
    assert not a["admitted"]
    assert g.gap_stats(("chr1",100,1200),obs,0)["admitted"] is False

def test_high_depth_does_not_replace_crossing():
    gap=("chr1",100,10100)
    obs=[(str(i),True,((100,5100),(5100,10100))) for i in range(4)]
    a=g.gap_stats(gap,obs,1)
    assert a["mean_primary_depth"]==4
    assert not a["admitted"]
    assert "Insufficient_reference_crossing_keys" in a["reasons"]

def test_low_tile_and_conflicting_primaries():
    obs=[(str(i),True,((80,5120),)) for i in range(10)]
    obs += [("conflict",True,((80,10120),)),("conflict",True,((90,10130),))]
    a=g.gap_stats(("chr1",100,10100),obs,1)
    assert not a["admitted"] and a["conflicting_local_primary_keys"]==1
    assert "Tile_depth_below_fold" in a["reasons"]

def test_budget():
    r=rows((1,2),(100002,100003),(200003,200004),(300004,300005))
    audits=[dict(chrom=c,start0=a,end0=b,admitted=True) for c,a,b in g.gaps_for(r)]
    p,status=g.proposed_regions(r,audits)
    assert p==r and status=="Withheld_total_gap_budget"

def test_union_preserves_exact_candidates():
    a=dict(circle=[(("chr1",1,3,"+"),)],open=[],junction=[])
    b=dict(circle=[[["chr1",1,3,"+"]],[["chr1",2,3,"+"]]],open=[],junction=[])
    assert len(g.union_hypotheses(a,b)["circle"])==2

def test_actual_indexed_bam(tmp_path):
    pysam=pytest.importorskip('pysam')
    p=tmp_path/"fixture.bam"
    header={"HD":{"SO":"coordinate"},"SQ":[{"SN":"chr1","LN":1000000}]}
    def record(name,start,cigar,flag,length,sa=None):
        r=pysam.AlignedSegment();r.query_name=name;r.flag=flag;r.reference_id=0
        r.reference_start=start;r.mapping_quality=60;r.cigarstring=cigar;r.query_sequence="A"*length
        if sa is not None:r.set_tag("SA",sa)
        return r
    obs=[record(f"depth_{i}",104980,"40040M",0,40040) for i in range(4)]
    for i in range(2):
        obs.extend([record(f"split_{i}",144900,"100M100S",0,200,"chr1,105001,+,100H100M,60,0;"),
                    record(f"split_{i}",105000,"100H100M",2048,100,"chr1,144901,+,100M100S,60,0;")])
    with pysam.AlignmentFile(p,"wb",header=header) as f:
        for x in sorted(obs,key=lambda v:v.reference_start):f.write(x)
    pysam.index(str(p))
    original=rows((100000,120000),(130000,150000))
    _,_,prov=read_bam_evidence_records(p,[Region(**x) for x in original],
                                      confirmed=True,settings=g.SETTINGS)
    d=dict(source=prov["source"],median_primary_depth=1)
    audits=g.audit_gaps(p,original,d,confirmed=True)
    assert len(audits)==1 and audits[0]["admitted"]
    plan,status=g.proposed_regions(original,audits)
    assert status=="Admitted"
    old=g.coherent(p,"fixture",original,d["source"])
    new=g.coherent(p,"fixture",plan,d["source"])
    assert old["n_circular_candidates"]==0 and new["n_circular_candidates"]>=1

    # The internal consumer preserves the original inventory and attaches the
    # independently reconstructed coherent graph. The public wrapper obtains
    # its baseline and depth discovery from live calls.
    fixture_ref=tmp_path/"ref.fa";fixture_ref.write_text(">chr1\n"+"A"*1000000+"\n")
    from genomeloom.analysis_job import _stamp
    baseline=dict(
        sample="fixture", source=d["source"], reference=dict(input_stamps={"reference":_stamp(fixture_ref)}),
        regions=original, scenarios=[dict(id="coherent_20",status="Searched",
            graph_sha256=old["graph_sha256"],circles=old["n_circular_candidates"],
            open=old["n_open_candidates"],circular_search=old["circular_search"],
            open_search=old["open_search"])],
        methods={"full":{**{k:old[k] for k in g.KEYS},"status":g.COMPLETE,"issues":[]}},
    )
    before=copy.deepcopy(baseline)
    gap,augmented=g._augment_live(p,baseline,d)
    assert gap["status"]=="Added_completed_coherent"
    assert len(augmented["circle"])>=1 and baseline==before

def test_explicit_opt_in():
    with pytest.raises(ValueError,match="opt into"):
        g.reconstruct_gap_augmented_bam("missing",sample="x",assembly="Synthetic",
            reference="missing",reference_sha256="0"*64)

def test_failed_preview_preserves_original(monkeypatch):
    b=dict(sample="x",source={},reference={},regions=rows((1,2),(3,4)),
           methods={"full":dict(circle=[("circle",)],open=[],junction=[],status=g.COMPLETE,issues=[])})
    before=copy.deepcopy(b)
    monkeypatch.setattr(g,"_verify_live_inputs",lambda *_:None)
    def fail(*args,**kwargs):raise ValueError("fixture failure")
    monkeypatch.setattr(g,"audit_gaps",fail)
    r,a=g._augment_live(None,b,{})
    assert r["status"]=="Preview_failed" and a["status"]==g.INCOMPLETE
    assert a["circle"]==b["methods"]["full"]["circle"] and b==before

def test_wrapper_uses_live_baseline(monkeypatch):
    baseline=dict(sample="x",source={},reference={},regions=[],
        methods={"full":dict(circle=[],junction=[],open=[],status="Not_searched_no_discovery_regions",issues=[])})
    monkeypatch.setattr(g,"discover_bam",lambda *a,**k:{"source":{}})
    monkeypatch.setattr(g,"replan_discovery",lambda d,**k:d)
    def live(*a,**k):
        assert k["variant"]=="local" and k["confirmed"]
        return baseline
    monkeypatch.setattr(g,"reconstruct_linked_bam",live)
    monkeypatch.setattr(g,"_verify_live_inputs",lambda *_:None)
    result=g.reconstruct_gap_augmented_bam(None,sample="x",assembly="Synthetic",
             reference=None,reference_sha256="0"*64,confirmed=True)
    assert result["original_linked"]==baseline
    assert result["gap_completion"]["status"]=="No_candidate_gaps"
    assert result["augmented_full"]==baseline["methods"]["full"]


def test_replay_saved_empty_and_changed_gap(tmp_path):
    import json
    from validation import validate_reference_gap_completion as v
    base=tmp_path/"base";preview=tmp_path/"preview";out=tmp_path/"out"
    (base/"results/samples").mkdir(parents=True)
    (preview/"samples").mkdir(parents=True)
    out.mkdir()
    s="GL-V4-001"
    old=base/"results/samples"/(s+".json")
    pre=preview/"samples"/(s+".json")
    old.write_text(json.dumps({"plans":{"linked":[]}}))
    pre.write_text(json.dumps({"candidate_gaps":[],"status":"No_candidate_gaps","expanded":None}))
    r=v.replay_one(base,preview,out,s,{})
    assert r["status"]=="Saved_no_candidate_gaps_replayed"
    pre.write_text(json.dumps({"candidate_gaps":[["chr1",100,200]],"status":"No_candidate_gaps","expanded":None}))
    with pytest.raises(ValueError,match="Candidate gap inventory differs"):
        v.replay_one(base,preview,out,s,{})
