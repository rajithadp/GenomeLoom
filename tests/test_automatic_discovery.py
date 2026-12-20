"""Conservative discovery replay, budget selection, real indexed fixtures and UI."""
from pathlib import Path
import os

import pytest
from genomeloom.automatic_discovery import (
    discovery_from_depths, expected_windows, lengths_from_bed, select_regions,
    discover_bam, reconstruct_discovered,
)


def _table(lengths, values):
    return "\n".join("\t".join(map(str, (*key, n))) for key,n in zip(expected_windows(lengths),values))+"\n"


def test_exact_inventory_reorder_and_rank():
    lengths={"chr8":500000,"chr1":500000}
    text=_table(lengths,[50000]*5+[50000,500000,600000,50000,50000])
    result=discovery_from_depths("\n".join(reversed(text.splitlines())),lengths)
    assert result["n_windows"]==10
    assert result["median_primary_depth"]==.5
    assert result["threshold"]==3
    assert result["discovered_regions"]==[dict(chrom="chr8",start0=100000,end0=300000,
        length_bp=200000,windows=2,mean_depth=5.5,fold_over_baseline=11)]
    assert result["plan"]["regions"]==[dict(chrom="chr8",start0=0,end0=400000)]
    assert result["plan"]["combined_span_bp"]==400000
    assert discovery_from_depths("Processing chr8...\n"+text,lengths,legacy_progress=True)["legacy_progress_lines"]==1
    for bad in (text+text.splitlines()[0]+"\n", "\n".join(text.splitlines()[1:]),
                text.replace("50000","-1",1), "Processing chr8...\n"+text):
        with pytest.raises(ValueError):
            discovery_from_depths(bad,lengths)


def test_zero_median_and_no_seeds_are_explicit():
    result=discovery_from_depths(_table({"chr1":300000},[0,0,350000]),{"chr1":300000})
    assert result["median_primary_depth"]==0
    assert result["threshold"]==3
    assert result["discovered_regions"]==[]
    assert result["plan"]["regions"]==[]


def test_bed_inventory_validated_against_all_autosomes():
    lengths={f"chr{i}":250000 for i in range(1,23)}
    bed="\n".join("\t".join(map(str,k)) for k in reversed(expected_windows(lengths)))
    assert lengths_from_bed(bed)==lengths
    with pytest.raises(ValueError,match="exactly tile"):
        lengths_from_bed(bed+"\n"+bed.splitlines()[0])


def test_padding_merge_and_budget_omissions():
    lengths={"chr1":10000000,"chr2":1000000}
    def seed(chrom,a,b):
        return dict(chrom=chrom,start0=a,end0=b,length_bp=b-a,windows=(b-a)//100000,
                    mean_depth=10,fold_over_baseline=20)
    result=select_regions([seed("chr1",0,6000000),seed("chr2",0,200000),
                           seed("chr2",300000,500000)],lengths)
    assert result["n_selected_seeds"]==2 and result["n_omitted_seeds"]==1
    assert result["seed_decisions"][0]["reason"]=="Combined-span budget"
    assert result["regions"]==[dict(chrom="chr2",start0=0,end0=600000)]


def _bam(path, *, closure=False):
    pysam=pytest.importorskip("pysam")
    header={"HD":{"SO":"coordinate"},"SQ":[{"SN":"chr1","LN":500000},{"SN":"chr8","LN":500000}]}
    with pysam.AlignmentFile(str(path),"wb",header=header) as f:
        for i,(flag,mapq,cigar,qlen) in enumerate([
            (0,60,"200000M",200000),(0,60,"200000M",200000),(0,20,"200000M",200000),
            (0,60,"100000M10000D90000M",190000),
            (0,19,"200000M",200000),(256,60,"200000M",200000),
            (2048,60,"200000M",200000),(1024,60,"200000M",200000),
            (512,60,"200000M",200000),
        ]):
            r=pysam.AlignedSegment()
            r.query_name=f"read{i}"; r.query_sequence="A"*qlen; r.flag=flag
            r.reference_id=1; r.reference_start=100000; r.mapping_quality=mapq
            r.cigarstring=cigar; f.write(r)
        if closure:
            # Two actual, reciprocal-SA head-to-tail records on each read key.
            # Write all low-position records first to preserve sorted order.
            for supplementary in (True, False):
                for i in range(2):
                    r=pysam.AlignedSegment()
                    r.query_name=f"closure{i}"; r.query_sequence="A"*200
                    r.flag=2048 if supplementary else 0; r.reference_id=1
                    r.reference_start=100000 if supplementary else 299900
                    r.mapping_quality=60
                    r.cigarstring="100S100M" if supplementary else "100M100S"
                    r.set_tag("SA","chr8,299901,+,100M100S,60,0;" if supplementary
                              else "chr8,100001,+,100S100M,60,0;")
                    f.write(r)
    pysam.index(str(path))
    return path


def test_indexed_bam_depth_filter_geometry_and_no_candidate(tmp_path):
    p=_bam(tmp_path/"example.bam")
    callbacks=[]
    d=discover_bam(p,sample="Invented",assembly="Synthetic",confirmed=True,progress=lambda *x:callbacks.append(x))
    assert callbacks==[(0,2,"chr1"),(1,2,"chr8"),(2,2,None)]
    assert d["n_windows"]==10
    assert d["depth_windows"][6:8]==[["chr8",100000,200000,400000],["chr8",200000,300000,390000]]
    assert d["plan"]["regions"]==[dict(chrom="chr8",start0=0,end0=400000)]
    report=reconstruct_discovered(d)
    assert report["n_candidates"]==0
    assert report["automatic_discovery"]["depth_windows"]==d["depth_windows"]
    assert report["bam_evidence"]["regions"]==d["plan"]["regions"]
    index=Path(str(p)+".bai")
    st=index.stat()
    os.utime(index,ns=(st.st_atime_ns,st.st_mtime_ns+1000000))
    with pytest.raises(ValueError,match="changed after discovery"):
        reconstruct_discovered(d)
    with pytest.raises(ValueError,match="22 named human autosomes"):
        discover_bam(p,sample="Invented",assembly="GRCh37",confirmed=True)
    with pytest.raises(ValueError,match="Confirm"):
        discover_bam(p,sample="Invented",assembly="Synthetic")


def test_automatic_workflow_local_opt_in_and_snapshot(tmp_path,monkeypatch):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest
    app=Path(__file__).resolve().parents[1]/"genomeloom/app.py"
    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("GENOMELOOM_ENABLE_ANALYSIS",raising=False)
    at=AppTest.from_file(str(app),default_timeout=30).run()
    at.sidebar.radio(key="workspace_mode").set_value("ecDNA analysis").run()
    assert at.radio(key="guided_workflow").value=="Automatic analysis (GenomeLoom)"
    assert not any(b.key=="automatic_run" for b in at.button)
    monkeypatch.setenv("GENOMELOOM_ENABLE_ANALYSIS","1")
    p=_bam(tmp_path/"example.bam",closure=True)
    at.run()
    at.text_input(key="automatic_bam_path").set_value(str(p))
    at.text_input(key="automatic_sample").set_value("Invented")
    at.selectbox(key="automatic_assembly").set_value("Synthetic")
    at.checkbox(key="automatic_confirm").set_value(True)
    at.run()
    at.button(key="automatic_run").click().run()
    assert not at.error and not at.exception
    assert next(m.value for m in at.metric if m.label=="Discovered regions")=="1"
    assert next(m.value for m in at.metric if m.label=="Generated candidates")=="1"
    assert next(m.value for m in at.metric if m.label=="Traversal length")=="200,000 bp"
    assert at.get("plotly_chart")
    before=at.session_state["automatic_discovery_result"]["report"]["graph_sha256"]
    next(c for c in at.checkbox if c.label=="Show autosomal depth profile").set_value(True).run()
    assert len(at.get("plotly_chart"))==2
    assert at.session_state["automatic_discovery_result"]["report"]["graph_sha256"]==before
    assert not any(t.label.startswith("Regions (0-based") for t in at.text_area)
    at.number_input(key="automatic_breakpoint_tolerance").set_value(5).run()
    assert not any(m.label=="Discovered regions" for m in at.metric)
    at.button(key="automatic_run").click().run()
    assert not at.error and not at.exception
    grouped=at.session_state["automatic_discovery_result"]["report"]["bam_evidence"]
    assert grouped["breakpoint_clustering"]["tolerance_bp"]==5
    assert next(m.value for m in at.metric if m.label=="Generated candidates")=="1"
    at.text_input(key="automatic_sample").set_value("Changed").run()
    assert not any(m.label=="Discovered regions" for m in at.metric)
