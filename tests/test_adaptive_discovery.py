"""Two-resolution coverage, distinct actual record linkage, and bounded replay."""
import json
from pathlib import Path
import zipfile

import pytest

from genomeloom.adaptive_discovery import (
    discovery_from_fine_depths, fine_windows, rank_linked_seeds,
    select_adaptive_regions, discover_adaptive_bam,
)
from genomeloom.automatic_discovery import discover_bam
from genomeloom.bam_reconstruction import Region, reconstruct_bam_regions
from validation.validate_adaptive_discovery import validate


def _table(lengths):
    return "".join(f"{c}\t{s}\t{e}\t{(e-s)*depth}\n" for c,s,e,depth in [
        (c,s,e,4 if c=="chr1" and 100000<=s<300000 else
         9 if c=="chr8" and 500000<=s<510000 else
         12 if c=="chr8" and 700000<=s<720000 else 0)
        for c,s,e in fine_windows(lengths)
    ])


def test_fine_inventory_coarse_preservation_and_order():
    lengths={"chr8":900123, "chr1":1000000}
    text=_table(lengths)
    d=discovery_from_fine_depths("\n".join(reversed(text.splitlines())), lengths)
    assert d["n_fine_windows"]==191
    assert d["coarse_discovery"]["plan"]["regions"]==[dict(chrom="chr1",start0=0,end0=400000)]
    assert d["coarse_discovery"]["threshold"]==3
    assert [(s["start0"],s["end0"],s["mean_depth"]) for s in d["additional_seeds"]]==[
        (700000,720000,12), (500000,510000,9)]
    assert d["additional_seeds"][0]["fold_over_baseline"] is None
    for bad in (text+text.splitlines()[0]+"\n", "\n".join(text.splitlines()[1:]),
                text.replace("\t0\n","\t-1\n",1)):
        with pytest.raises(ValueError):
            discovery_from_fine_depths(bad,lengths)


def _seed(chrom,start,end,n):
    return dict(chrom=chrom,start0=start,end0=end,verified_read_keys=n)


def test_selection_preserves_coarse_and_budget_decisions():
    old=[Region("chr1",0,400000)]+[Region(f"chr{i}",0,200000) for i in range(2,8)]
    lengths={f"chr{i}":1000000 for i in range(1,11)}
    ranked=[_seed("chr8",500000,510000,47),_seed("chr9",500000,520000,13),
            _seed("chr10",40000,50000,1)]
    plan=select_adaptive_regions(old,ranked,lengths)
    assert plan["n_selected_fine_seeds"]==1
    assert plan["n_omitted_fine_seeds"]==2
    assert plan["regions"][-1]==dict(chrom="chr8",start0=480000,end0=530000)
    assert [d["reason"] for d in plan["seed_decisions"]]==[
        None,"Region-count budget","Insufficient verified read keys"]
    assert select_adaptive_regions([],ranked,lengths)["regions"]==[]
    plan=select_adaptive_regions([Region("chr1",0,4_990_000)],
                                  ranked, {**lengths,"chr1":5_000_000})
    assert plan["seed_decisions"][0]["reason"]=="Combined-span budget"


def _bam(path):
    pysam=pytest.importorskip("pysam")
    header={"HD":{"SO":"coordinate"},"SQ":[{"SN":c,"LN":1000000} for c in ("chr1","chr8")],
            "RG":[{"ID":"A"},{"ID":"B"}]}
    with pysam.AlignmentFile(str(path),"wb",header=header) as f:
        def add(name, rg, chrom, pos, cigar, qlen, flag=0, mapq=60, sa=None):
            r=pysam.AlignedSegment()
            r.query_name=name; r.query_sequence="A"*qlen
            r.flag=flag; r.reference_id=chrom; r.reference_start=pos
            r.mapping_quality=mapq; r.cigarstring=cigar
            r.set_tag("RG",rg)
            if sa:
                r.set_tag("SA",sa)
            f.write(r)
        for i in range(4):
            add("coarse"+str(i),"A",0,100000,"200000M",200000)
        # Duplicate hints on each key must count once; same name across RGs
        # is two distinct read keys. Phantom never has an actual target.
        hint="chr8,501001,+,1000S1000M,60,0;"
        for rg in ("A","B"):
            add("linked",rg,0,200000,"1000M1000S",2000,sa=hint+hint)
        add("phantom","A",0,200000,"1000M1000S",2000,sa=hint)
        add("wrong_strand","A",0,200000,"1000M1000S",2000,sa=hint)
        add("excluded","A",0,200000,"1000M1000S",2000,sa=hint,mapq=255)
        for i in range(4):
            add("fine"+str(i),"A",1,500000,"10000M",10000)
        for rg in ("A","B"):
            add("linked",rg,1,501000,"1000S1000M",2000,flag=2048,
                sa="chr1,200001,+,1000M1000S,60,0;")
        add("wrong_strand","A",1,501000,"1000S1000M",2000,flag=2064)
        for i in range(6):
            add("unlinked"+str(i),"A",1,700000,"10000M",10000)
    pysam.index(str(path))
    return path


def test_live_rank_and_actual_record_matching(tmp_path):
    p=_bam(tmp_path/"invented.bam")
    coarse=discover_bam(p,sample="Invented",assembly="Synthetic",confirmed=True)
    adaptive,text=discover_adaptive_bam(p,sample="Invented",assembly="Synthetic",confirmed=True)
    assert adaptive["coarse_discovery"]["depth_windows"]==coarse["depth_windows"]
    assert adaptive["coarse_discovery"]["plan"]==coarse["plan"]
    ranked=adaptive["ranked_seeds"]
    assert [(r["start0"],r["original_depth_rank"],r["hint_read_keys"],r["verified_read_keys"])
            for r in ranked]==[(500000,2,4,2),(700000,1,0,0)]
    assert adaptive["plan"]["regions"]==[
        dict(chrom="chr1",start0=0,end0=400000),
        dict(chrom="chr8",start0=480000,end0=530000)]
    assert adaptive["linkage_diagnostics"]["seeds_with_verified_links"]==1
    assert "phantom" not in json.dumps(adaptive) and "wrong_strand" not in json.dumps(adaptive)
    replay,_=discover_adaptive_bam(p,sample="Invented",assembly="Synthetic",confirmed=True,depth_text=text)
    assert replay["ranked_seeds"]==ranked
    assert replay["plan"]==adaptive["plan"]
    assert replay["source"]["depth_origin"].startswith("Supplied table")
    with pytest.raises(ValueError,match="Confirm"):
        discover_adaptive_bam(p,sample="Invented",assembly="Synthetic")


def test_full_saved_validation_replays_original(tmp_path):
    p=_bam(tmp_path/"invented.bam")
    d,text=discover_adaptive_bam(p,sample="Invented",assembly="Synthetic",confirmed=True)
    coarse=d["coarse_discovery"]
    original=reconstruct_bam_regions(
        p,[Region(**r) for r in coarse["plan"]["regions"]],
        sample="Invented",assembly="Synthetic",confirmed=True)
    breakpoint=tmp_path/"original.zip"
    depth=tmp_path/"depth.zip"
    ranking=tmp_path/"ranking.json"
    with zipfile.ZipFile(breakpoint,"w") as z:
        z.writestr("report_0bp.json",json.dumps(original))
    with zipfile.ZipFile(depth,"w") as z:
        z.writestr("depth_10kb.tsv",text)
        z.writestr("fine_scale_seeds.json",json.dumps(dict(
            window_bp=10000, median_primary_depth=coarse["median_primary_depth"],
            threshold=coarse["threshold"], original_regions=coarse["plan"]["regions"],
            additional_seeds=d["additional_seeds"])))
    ranking.write_text(json.dumps(d["ranked_seeds"]))
    out=tmp_path/"validation"
    rows=validate(p,breakpoint,out,depth_bundle=depth,ranking=ranking,confirmed=True,tolerances=[0])
    assert len(rows)==1 and rows[0]["original_junctions"]==0
    assert rows[0]["expanded_junctions"]==1 and rows[0]["added_region_junctions"]==1
    assert (out/"expanded_report_0bp.json").is_file()
    assert (out/"summary.tsv").is_file()
    with pytest.raises(ValueError,match="Choose a new"):
        validate(p,breakpoint,out,depth_bundle=depth,ranking=ranking,confirmed=True,tolerances=[0])


def test_partial_terminal_window_not_a_fine_seed():
    lengths={"chr1":110123}
    text="".join(f"{c}\t{s}\t{e}\t{(e-s)*100 if e-s!=10000 else 0}\n"
                 for c,s,e in fine_windows(lengths))
    d=discovery_from_fine_depths(text,lengths)
    assert d["additional_seeds"]==[]


def test_padding_merges_without_replacing_coarse():
    old=[Region("chr1",100000,400000)]
    ranked=[_seed("chr1",410000,420000,2),
            _seed("chr1",425000,430000,2)]
    plan=select_adaptive_regions(old,ranked,{"chr1":1000000})
    assert plan["regions"]==[dict(chrom="chr1",start0=100000,end0=440000)]
    assert plan["n_selected_fine_seeds"]==1
    assert plan["seed_decisions"][1]["reason"]=="Seed already covered"
    assert plan["seed_decisions"][1]["seed_fully_in_selected_regions"]


def test_screen_budget_fails_without_partial_ranking(tmp_path,monkeypatch):
    import genomeloom.adaptive_discovery as module
    p=_bam(tmp_path/"invented.bam")
    monkeypatch.setattr(module,"MAX_SCREEN_FETCH",1)
    with pytest.raises(ValueError,match="no partial ranking"):
        discover_adaptive_bam(p,sample="Invented",assembly="Synthetic",confirmed=True)


def test_adaptive_reconstruction_retains_coarse_dosage_baseline(tmp_path):
    import os
    from genomeloom.adaptive_discovery import reconstruct_adaptive_discovered
    from genomeloom.relative_dosage import measure_relative_dosage
    p=_bam(tmp_path/"invented.bam")
    d,text=discover_adaptive_bam(p,sample="Invented",assembly="Synthetic",confirmed=True)
    r=reconstruct_adaptive_discovered(d)
    assert r["bam_evidence"]["regions"]==d["plan"]["regions"]
    assert r["adaptive_discovery"]["plan"]==d["plan"]
    assert r["automatic_discovery"]["plan"]==d["coarse_discovery"]["plan"]
    assert r["automatic_discovery"]["depth_windows"]==d["coarse_discovery"]["depth_windows"]
    assert r["automatic_discovery"]["source"]["coverage_primitive"]=="samtools bedcov -Q 20 -G 0xf04 -j -X"
    dosage=measure_relative_dosage(r,r["automatic_discovery"])
    assert dosage["baseline_primary_depth"]==d["coarse_discovery"]["median_primary_depth"]
    replay,_=discover_adaptive_bam(p,sample="Invented",assembly="Synthetic",confirmed=True,depth_text=text)
    with pytest.raises(ValueError,match="live adaptive depth"):
        reconstruct_adaptive_discovered(replay)
    idx=Path(str(p)+".bai")
    st=idx.stat()
    os.utime(idx,ns=(st.st_atime_ns,st.st_mtime_ns+1000000))
    with pytest.raises(ValueError,match="changed after discovery"):
        reconstruct_adaptive_discovered(d)


def test_adaptive_automatic_ui_opt_in_and_mode_invalidation(tmp_path,monkeypatch):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest
    app=Path(__file__).resolve().parents[1]/"genomeloom/app.py"
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("GENOMELOOM_ENABLE_ANALYSIS","1")
    p=_bam(tmp_path/"invented.bam")
    at=AppTest.from_file(str(app),default_timeout=30).run()
    at.sidebar.radio(key="workspace_mode").set_value("ecDNA analysis").run()
    at.text_input(key="automatic_bam_path").set_value(str(p))
    at.text_input(key="automatic_sample").set_value("Invented")
    at.selectbox(key="automatic_assembly").set_value("Synthetic")
    at.checkbox(key="automatic_confirm").set_value(True)
    at.run()
    assert at.checkbox(key="automatic_adaptive").value is False
    at.button(key="automatic_run").click().run()
    assert not at.error and not at.exception
    coarse=at.session_state["automatic_discovery_result"]
    assert coarse["adaptive"] is False
    assert "adaptive_discovery" not in coarse["report"]
    at.checkbox(key="automatic_adaptive").set_value(True).run()
    assert not any(m.label=="Generated candidates" for m in at.metric)
    at.button(key="automatic_run").click().run()
    assert not at.error and not at.exception
    snap=at.session_state["automatic_discovery_result"]
    assert snap["adaptive"] is True
    assert snap["report"]["bam_evidence"]["regions"]==snap["discovery"]["plan"]["regions"]
    assert snap["fine_depth_text"]
    assert next(m.value for m in at.metric if m.label=="Additional fine-scale seeds")=="2"
    assert next(m.value for m in at.metric if m.label=="Selected fine-scale seeds")=="1"
    assert next(m.value for m in at.metric if m.label=="Candidates overlapping selected fine seed cores")=="0"
    assert any("Download fine-scale depth windows" in d.label for d in at.get("download_button"))
    assert snap["report"]["automatic_discovery"]["plan"]==coarse["discovery"]["plan"]
    # Fine discovery still supports the existing dosage panel on expanded graph segments.
    next(b for b in at.button if b.label=="Measure relative dosage").click().run()
    assert not at.error and not at.exception
    assert any(m.label=="Median primary-depth baseline" for m in at.metric)
    at.checkbox(key="automatic_adaptive").set_value(False).run()
    assert not any(m.label=="Generated candidates" for m in at.metric)


def test_adaptive_no_coarse_seed_does_not_infer_graph(tmp_path):
    pysam=pytest.importorskip("pysam")
    from genomeloom.adaptive_discovery import reconstruct_adaptive_discovered
    p=tmp_path/"empty.bam"
    with pysam.AlignmentFile(str(p),"wb",header={"HD":{"SO":"coordinate"},"SQ":[{"SN":"chr1","LN":400000}]}):
        pass
    pysam.index(str(p))
    d,text=discover_adaptive_bam(p,sample="Empty",assembly="Synthetic",confirmed=True)
    assert d["plan"]["regions"]==[]
    assert d["plan"]["n_selected_fine_seeds"]==0
    assert reconstruct_adaptive_discovered(d) is None
