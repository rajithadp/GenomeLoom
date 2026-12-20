"""Matched primary depth and conditional relative ceilings; invented data only."""
from copy import deepcopy
from pathlib import Path
import json

import pytest

from genomeloom.automatic_discovery import discovery_from_depths,discover_bam
from genomeloom.bam_reconstruction import reconstruct_bam_regions,Region
from genomeloom.reconstruction_engine import reconstruct,SearchLimits
from genomeloom.relative_dosage import (
    PRIMITIVE,_digest, _parse_segments, measure_primary_segment_counts,
    relative_dosage_from_counts,measure_relative_dosage,
)
from validation.validate_relative_dosage import direct_primary_counts


def _fixture(*,bases=200000,length=1000):
    # Synthetic tandem-repeat candidate: a circle versus an open path
    # containing two copies of the loop segment and both flanks.
    segments=[dict(id="L",chrom="chr8",start0=0,end0=1000),
              dict(id="A",chrom="chr8",start0=1000,end0=1000+length),
              dict(id="R",chrom="chr8",start0=1000+length,end0=2000+length)]
    def edge(id,a,b,kind):
        return dict(id=id,a=dict(segment=a,side="R"),b=dict(segment=b,side="L"),kind=kind)
    g=dict(schema_version=1,sample="Invented",assembly="Synthetic",coordinate_system="0-based half-open",
           segments=segments,junctions=[edge("left","L","A","reference"),edge("right","A","R","reference"),
                                        edge("loop","A","A","variant")])
    r=reconstruct(g,SearchLimits(5,3))
    d=discovery_from_depths(f"chr8\t0\t100000\t{bases}\n",{"chr8":100000})
    source=dict(sample="Invented",assembly="Synthetic",input_stamps={"invented":1},bam_header_sha256="invented",coverage_primitive=PRIMITIVE)
    d["source"]=source
    r["bam_evidence"]=dict(graph=g,source=source,regions=[dict(chrom="chr8",start0=0,end0=2000+length)])
    m=dict(graph_sha256=r["graph_sha256"],discovery_sha256=_digest(d),source=source,
           coverage_primitive=PRIMITIVE,matched_alignment_bases={"L":20000,"A":20*length,"R":20000})
    return r,d,m


def test_relative_ceiling_repeated_segments_and_original_report_unchanged():
    r,d,m=_fixture()
    old=deepcopy(r)
    result=relative_dosage_from_counts(r,d,m)
    assert r==old
    assert result["baseline_primary_depth"]==2
    assert result["absolute_copy_number"]==result["physical_localisation"]=="Not_assessed"
    assert all(x["relative_depth"]==10 for x in result["segment_depth"])
    circle=[x for x in result["candidate_dosage"] if x["topology"]=="Circular"]
    opened=[x for x in result["candidate_dosage"] if x["topology"]=="Open"]
    assert len(circle)==1 and circle[0]["conditional_relative_ceiling"]==10
    assert {x["conditional_relative_ceiling"] for x in opened}=={5,10/3}
    assert all(x["limiting_segments"]==["A"] for x in opened)
    assert all(x["capacity_status"]=="All_segments_assessed" for x in result["candidate_dosage"])
    assert json.loads(json.dumps(result,allow_nan=False))==result


def test_short_and_zero_baseline_are_explicit():
    r,d,m=_fixture(length=1)
    result=relative_dosage_from_counts(r,d,m)
    circle=next(x for x in result["candidate_dosage"] if x["topology"]=="Circular")
    assert circle["conditional_relative_ceiling"] is None
    assert circle["capacity_status"]=="Not_assessed"
    assert circle["unassessed_segments"][0]["reason"]=="Below_minimum_segment_length"
    assert all(x["capacity_status"]=="Partial" for x in result["candidate_dosage"] if x["topology"]=="Open")
    r,d,m=_fixture(bases=0)
    result=relative_dosage_from_counts(r,d,m)
    assert result["normalization_status"]=="Zero_baseline"
    assert all(x["conditional_relative_ceiling"] is None for x in result["candidate_dosage"])


def test_refuse_mismatched_filters_snapshot_counts_and_baseline():
    r,d,m=_fixture()
    for changed in ("hash","primitive","missing","invalid_count"):
        bad=deepcopy(m)
        if changed=="hash":bad["graph_sha256"]="wrong"
        if changed=="primitive":bad["coverage_primitive"]="different"
        if changed=="missing":del bad["matched_alignment_bases"]["A"]
        if changed=="invalid_count":bad["matched_alignment_bases"]["A"]=-1
        with pytest.raises(ValueError):
            relative_dosage_from_counts(r,d,bad)
    bad=deepcopy(d)
    bad["median_primary_depth"]=3
    with pytest.raises(ValueError,match="replay differs"):
        relative_dosage_from_counts(r,bad,m)
    bad=deepcopy(d)
    bad["source"]["bam_header_sha256"]="wrong"
    with pytest.raises(ValueError,match="same file snapshot"):
        relative_dosage_from_counts(r,bad,m)
    bad=deepcopy(d)
    bad["snapshot_sha256"]="wrong"
    with pytest.raises(ValueError,match="snapshot hash"):
        relative_dosage_from_counts(r,bad,m)


def test_exact_segment_count_inventory():
    r,_,_=_fixture()
    ss=r["source_graph"]["segments"]
    text="chr8\t0\t1000\t10\nchr8\t1000\t2000\t20\nchr8\t2000\t3000\t30\n"
    assert _parse_segments(text,ss)=={"L":10,"A":20,"R":30}
    for bad in (text+"chr8\t0\t1000\t10\n",text.splitlines()[0],text.replace("3000","3001")):
        with pytest.raises(ValueError):
            _parse_segments(bad,ss)


def _bam(path):
    pysam=pytest.importorskip("pysam")
    header={"HD":{"SO":"coordinate"},"SQ":[{"SN":"chr8","LN":100000}]}
    # Same reference start; M, D, N, I, =, X and excluded flags.
    rows=[(0,60,"1000M",1000),(0,20,"500M50D500M",1000),
          (0,60,"500M10I500M",1010),(0,60,"250=10X740M",1000),
          (0,60,"400M100N600M",1000),(2048,60,"1500M",1500),
          (256,60,"1000M",1000),(1024,60,"1000M",1000),(512,60,"1000M",1000),
          (0,19,"1000M",1000)]
    with pysam.AlignmentFile(str(path),"wb",header=header) as f:
        for i,(flag,mapq,cigar,qlen) in enumerate(rows):
            r=pysam.AlignedSegment()
            r.query_name=f"r{i}"
            r.query_sequence="A"*qlen
            r.flag=flag
            r.reference_id=0
            r.reference_start=500
            r.mapping_quality=mapq
            r.cigarstring=cigar
            f.write(r)
    pysam.index(str(path))
    return path


def test_live_matched_filter_excludes_supplementary_and_deletions(tmp_path):
    p=_bam(tmp_path/"invented.bam")
    discovery=discover_bam(p,sample="Invented",assembly="Synthetic",confirmed=True)
    assert discovery["median_primary_depth"]==5000/100000
    report=reconstruct_bam_regions(p,[Region("chr8",0,2000)],sample="Invented",assembly="Synthetic",confirmed=True)
    m=measure_primary_segment_counts(report,discovery)
    assert list(m["matched_alignment_bases"].values())==[5000]
    assert direct_primary_counts(report["source_graph"],m["source"])==m["matched_alignment_bases"]
    # Existing structural depth uses distinct detailed alignment filters, including the supplementary record.
    assert report["bam_evidence"]["segment_depth"][0]["matched_alignment_bases"]==5500
    result=measure_relative_dosage(report,discovery)
    assert result["segment_depth"][0]["mean_primary_depth"]==2.5
    assert result["segment_depth"][0]["relative_depth"]==50
    assert not result["candidate_dosage"]


def test_live_source_stamp_changes_fail_closed(tmp_path):
    import os
    p=_bam(tmp_path/"invented.bam")
    d=discover_bam(p,sample="Invented",assembly="Synthetic",confirmed=True)
    r=reconstruct_bam_regions(p,[Region("chr8",0,2000)],sample="Invented",assembly="Synthetic",confirmed=True)
    stat=p.stat()
    os.utime(p,ns=(stat.st_atime_ns,stat.st_mtime_ns+1000000))
    with pytest.raises(ValueError,match="changed since discovery"):
        measure_primary_segment_counts(r,d)


def test_saved_exact_bundle_validator_and_opt_in_view(tmp_path):
    import zipfile
    pytest.importorskip("streamlit")
    from validation.validate_relative_dosage import validate
    from streamlit.testing.v1 import AppTest
    p=_bam(tmp_path/"invented.bam")
    r=reconstruct_bam_regions(p,[Region("chr8",0,2000)],sample="Invented",assembly="Synthetic",confirmed=True)
    bundle=tmp_path/"invented.zip"
    with zipfile.ZipFile(bundle,"w") as z:
        z.writestr("report_0bp.json",json.dumps(r))
    out=tmp_path/"audit"
    validate(p,bundle,out)
    result=json.loads((out/"relative_dosage.json").read_text())
    assert result["segment_depth"][0]["matched_primary_alignment_bases"]==5000
    d=json.loads((out/"discovery.json").read_text())
    r["automatic_discovery"]=dict(snapshot_sha256=_digest(d),**d)
    code="""import json
from genomeloom.relative_dosage_view import show_relative_dosage
show_relative_dosage(json.loads(%r), "fixture")
""" % json.dumps(r)
    at=AppTest.from_string(code,default_timeout=30).run()
    assert not at.error and not at.exception and not at.metric
    at.button(key="relative_dosage_measure_fixture").click().run()
    assert not at.error and not at.exception
    assert next(m.value for m in at.metric if m.label=="Median primary-depth baseline")=="0.050×"
