"""Invented fixtures: exact sums, footprint invariance and live BAM replay."""
from copy import deepcopy
import json
import zipfile

import pytest

from genomeloom.candidate_prioritisation import family_id, architecture_key
from genomeloom.family_dosage import (
    ExactDepthIndex, footprint, depth_atoms, assess_families, digest,
)
from validation.validate_family_dosage import (
    independent_counts, independent_footprint, _identity, _regions_cover,
    validate_live, _sha,
)


def family(runs,topology="circular",rank=1):
    return dict(sample="Invented",assembly="Synthetic",topology=topology,
                family_id=family_id("Invented","Synthetic",topology=="circular",tuple(tuple(x) for x in runs)),
                exact_reference_runs=[list(s) for s in runs],review_order=rank,review_tier="Observed_in_strict_graph",
                traversal_length_bp=sum(b-a for _,a,b,_ in runs),reference_run_occurrences=len(runs))


def assess(fs,rows,baseline=2,minimum=1000):
    k=("Invented","Synthetic")
    return assess_families(fs,{k:ExactDepthIndex(rows)},{k:baseline},{k:{"chr8":100000}},min_interval_bp=minimum)


def test_footprint_overlap_repeat_and_orientation():
    runs=[("chr8",0,2000,"+"),("chr8",1000,3000,"-"),("chr8",1000,2000,"+")]
    expect=(("chr8",0,1000,1),("chr8",1000,2000,3),("chr8",2000,3000,1))
    assert footprint(runs)==expect==independent_footprint(runs)
    assert footprint(list(reversed(runs)))==expect


def test_collinear_runs_merge_for_depth_only():
    r=[("chr8",0,1000,"+"),("chr8",1000,2000,"-")]
    assert footprint(r)==(("chr8",0,2000,1),)
    assert footprint(r)==independent_footprint(r)


def test_exact_sum_can_use_signed_difference_but_never_interpolation():
    rows=[("chr8",0,10000,500),("chr8",0,1000,200),("chr8",3000,10000,100)]
    idx=ExactDepthIndex(rows)
    assert idx.count("chr8",1000,3000)==200
    assert idx.count("chr8",1000,2000) is None
    assert idx.count("chr8",1000,10000)==300
    q=[("chr8",1000,3000),("chr8",1000,2000),("chr8",1000,10000)]
    assert independent_counts(rows,q)=={x:idx.count(*x) for x in q}


def test_overlapping_but_disconnected_measurements_do_not_infer_exact_subinterval():
    idx=ExactDepthIndex([("chr8",0,1000,10),("chr8",500,1500,20)])
    assert idx.count("chr8",500,1000) is None
    assert idx.count("chr8",0,1500) is None


@pytest.mark.parametrize("rows",[
    [("chr8",0,10,5),("chr8",0,10,6)],
    [("chr8",0,10,5),("chr8",0,5,10)],
    [("chr8",0,10,-1)],
    [("chr8",0,10,1.5)],
])
def test_bad_exact_sums_fail_closed(rows):
    with pytest.raises(ValueError):
        ExactDepthIndex(rows)


def test_same_coordinate_profile_does_not_distinguish_topologies_or_change_review_order():
    runs=[("chr8",1000,3000,"+"),("chr8",1000,3000,"-")]
    fs=[family(runs,"circular",rank=2),family(runs,"open",rank=7)]
    old=deepcopy(fs)
    r=assess(fs,[("chr8",1000,3000,40000)])
    assert fs==old
    assert len(r["profiles"])==1
    assert r["profiles"][0]["same_profile_in_both_topologies"]
    assert r["profiles"][0]["conditional_relative_ceiling"]==5
    assert [x["review_order"] for x in r["families"]]==[2,7]


def test_partial_and_zero_depth_are_not_missing():
    f=family([("chr8",0,1000,"+"),("chr8",3000,5000,"+")])
    r=assess([f],[("chr8",0,1000,0)])
    p=r["profiles"][0]
    assert p["capacity_status"]=="Partial"
    assert p["conditional_relative_ceiling"]==0
    assert p["assessed_footprint_bp"]==1000
    assert p["unassessed_interval_reasons"]=={"No_exact_depth_sum":1}
    r=assess([f],[("chr8",0,5000,900)])
    assert r["profiles"][0]["capacity_status"]=="Not_assessed"
    assert r["profiles"][0]["conditional_relative_ceiling"] is None


def test_short_and_zero_baseline_explicit():
    f=family([("chr8",0,100,"+"),("chr8",3000,5000,"+")])
    r=assess([f],[("chr8",0,100,1000),("chr8",3000,5000,4000)])
    assert r["profiles"][0]["capacity_status"]=="Partial"
    assert r["profiles"][0]["unassessed_interval_reasons"]=={"Below_minimum_interval_length":1}
    r=assess([f],[("chr8",0,100,1000),("chr8",3000,5000,4000)],baseline=0)
    assert r["profiles"][0]["conditional_relative_ceiling"] is None
    assert r["profiles"][0]["unassessed_interval_reasons"]=={"Zero_baseline":2}


def test_atoms_reconstruct_requested_sums_and_avoid_gaps():
    a=depth_atoms([("chr8",0,20),("chr8",10,30),("chr8",40,50),("chr8",5,15)])
    assert a==[("chr8",0,5),("chr8",5,10),("chr8",10,15),("chr8",15,20),("chr8",20,30),("chr8",40,50)]
    i=ExactDepthIndex([(c,x,y,y-x) for c,x,y in a])
    assert i.count("chr8",5,15)==10
    assert i.count("chr8",20,50) is None


def test_tampered_family_rejected():
    f=family([("chr8",0,1000,"+")]);f["traversal_length_bp"]=2000
    with pytest.raises(ValueError,match="length"):
        assess([f],[("chr8",0,1000,10)])


def test_source_and_regions_guards():
    source=dict(bam_header_sha256="hash",input_stamps={"bam":{"bytes":10,"path":"a"},"bai":{"bytes":2}})
    remount=deepcopy(source);remount["input_stamps"]["bam"]["path"]="b"
    assert _identity(source,remount)=="Confirmed_declared_source_header_and_sizes_not_full_checksum"
    remount["input_stamps"]["bam"]["bytes"]=11
    with pytest.raises(ValueError,match="sizes"):
        _identity(source,remount)
    _regions_cover([dict(chrom="chr8",start0=0,end0=10),dict(chrom="chr8",start0=10,end0=20)],[("chr8",0,20)])
    with pytest.raises(ValueError,match="outside"):
        _regions_cover([dict(chrom="chr8",start0=0,end0=10)],[("chr8",0,20)])


def test_live_bam_end_to_end_invented_family(tmp_path):
    pysam=pytest.importorskip("pysam")
    from validation.validate_bam_reconstruction import create_fixture_bam, REGIONS
    from genomeloom.bam_reconstruction import reconstruct_bam_regions
    from genomeloom.automatic_discovery import discover_bam
    from genomeloom.relative_dosage import measure_primary_segment_counts,relative_dosage_from_counts
    from genomeloom.reference_run_search import reconstruct_reference_runs,ReferenceRunLimits
    original=create_fixture_bam(tmp_path/"short.bam")
    bam=tmp_path/"long.bam"
    # Preserve invented records while making complete 100 kb reference windows.
    with pysam.AlignmentFile(original,"rb") as src:
        h=src.header.to_dict()
        for s in h["SQ"]: s["LN"]=100000
        with pysam.AlignmentFile(bam,"wb",header=h) as dst:
            for read in src:dst.write(read)
    pysam.index(str(bam))
    sample="COLO320DM";assembly="Synthetic"
    r=reconstruct_bam_regions(bam,REGIONS,sample=sample,assembly=assembly,confirmed=True)
    d=discover_bam(bam,sample=sample,assembly=assembly,confirmed=True)
    m=measure_primary_segment_counts(r,d);dose=relative_dosage_from_counts(r,d,m)
    db=tmp_path/"dose.zip"
    with zipfile.ZipFile(db,"w") as z:
        for name,value in (("discovery",d),("exact_reconstruction",r),("primary_measurement",m),("relative_dosage",dose)):
            z.writestr(name+".json",json.dumps(value))
    bundle=tmp_path/"ambiguity.zip"
    with zipfile.ZipFile(bundle,"w") as z:z.writestr(sample+"/strict_reconstruction.json",json.dumps(r))
    rr=reconstruct_reference_runs(r["source_graph"],ReferenceRunLimits(4))
    fs=[]
    for circ in (True,False):
        topology="circular" if circ else "open"
        for c in rr[topology+"_candidates"]:
            key=architecture_key(c,circ)
            fs.append(dict(sample=sample,assembly=assembly,topology=topology,
                family_id=family_id(sample,assembly,circ,key),exact_reference_runs=[list(s) for s in key],
                review_order=len(fs)+1,review_tier="Observed_in_strict_graph",traversal_length_bp=c["traversal_length_bp"],
                reference_run_occurrences=len(key)))
    assert fs
    plan=dict(schema_version=1,input_archive_sha256=_sha(bundle),samples={sample:{"strict_graph_sha256":r["graph_sha256"]}},families=fs)
    path=tmp_path/"plan.json";path.write_text(json.dumps(dict(**plan,plan_sha256=digest(plan))))
    out=tmp_path/"result"
    result=validate_live(path,bundle,db,bam,sample,out,confirmed=True)
    assert result["live_atom_cigar_oracle"]==result["archive_depth_windows_replay"]=="PASS"
    assert result["n_families"]==len(fs) and result["review_order_changed"] is False
    assert (out/"live_atom_depth.tsv").is_file()
