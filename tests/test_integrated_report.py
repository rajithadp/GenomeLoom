import gzip
import io
import json
import zipfile

import pytest

from genomeloom.integrated_report import build_amplicon_report, report_summary, build_report_bundle, render_report_html
from genomeloom.amplicons import parse_cycles
from genomeloom.breakpoint_graph import parse_graph
from genomeloom.copy_number_flow import audit_copy_number_flow
from genomeloom.graph_consistency import GraphIndex,audit_path
from test_graph_read_evidence import FIXTURE_CYCLES,FIXTURE_GRAPH,_start_app
from test_junction_evidence import make_bam,S

def build(c=FIXTURE_CYCLES,g=FIXTURE_GRAPH,**kw):
    args=dict(cycles_file="fixture_cycles.txt",graph_file="fixture_graph.txt",assembly="GRCh38",
              path_id=1,origin="1-based inclusive")
    args.update(kw)
    return build_amplicon_report(c,g,**args)


def test_all_path_demand_and_selected_contribution():
    c=FIXTURE_CYCLES+"Cycle=2;Copy_count=4;Segments=1+\n"
    r=build(c)
    assert r["selected_path"]["path_id"]==1
    assert len(r["structure"]["all_path_summaries"])==2
    assert r["flow"]["status"]=="Audited"
    assert all(x["reported_path_demand"]==7 and x["selected_path_demand"]==3
               for x in r["flow"]["selected_groups"])
    expected=audit_copy_number_flow(parse_cycles(c),parse_graph(FIXTURE_GRAPH),"fixture_cycles.txt")
    assert [r["flow"][k] for k in ("summary","groups","vertices")]==list(expected)


def test_optional_omissions_not_zeros():
    r=build(origin=None)
    assert r["annotations"]["status"]=="Not_requested"
    assert all(x["status"]=="Not_requested" for x in r["annotations"]["tracks"])
    assert r["reads"]["status"]=="Not_requested" and r["reads"]["plan"] is None
    d={x["measure"]:x["value"] for x in report_summary(r)}
    assert d["Unique junction scans completed"] is None
    assert d["Circular closure read assessment"]=="Not assessed"


def test_pathless_and_inconsistent():
    r=build("Interval\t1\tchr8\t1001\t3100\n",path_id=None)
    assert r["selected_path"] is None
    assert r["flow"]["status"]=="No_reported_paths"
    assert r["reads"]["status"]=="No_reported_paths"
    r=build(g=FIXTURE_GRAPH.rsplit("discordant",1)[0])
    assert not r["selected_path"]["graph_consistent"]
    assert r["flow"]["status"]=="Not_assessed" and r["flow"]["summary"] is None
    assert r["reads"]["status"]=="No_eligible_junctions"


def test_annotation_hash_partial_and_no_overlap(tmp_path):
    p=tmp_path/"genes.gtf.gz"
    with gzip.open(p,"wt") as f:
        f.write('chr8\tdemo\tgene\t1001\t1100\t.\t+\t.\tgene_id "X"; gene_name "Test";\n')
    r=build(annotation_files=[(str(p),"GTF","Genes"),(str(tmp_path/"absent.bed"),"BED","Regulatory intervals")],
            confirmed=True,sample="Fixture",annotation_assembly="GRCh38")
    assert r["annotations"]["status"]=="Partially_assessed"
    a,b=r["annotations"]["tracks"]
    from hashlib import sha256
    assert a["raw_file_sha256"]==sha256(p.read_bytes()).hexdigest()
    assert a["n_overlapping_records"]==a["n_full_reference_coverage"]==1
    assert b["status"]=="Not_assessed" and b["n_records"] is None
    q=tmp_path/"away.bed"
    q.write_text("chr9\t0\t10\n")
    r=build(annotation_files=[(str(q),"BED","Regulatory intervals")],
            confirmed=True,sample="Fixture",annotation_assembly="GRCh38")
    a=r["annotations"]["tracks"][0]
    assert a["status"]=="Projected" and not a["exact_chromosome_match"]
    assert a["n_overlapping_records"]==0


def test_read_profile_matches_direct_scan_and_bundle(tmp_path):
    from genomeloom.junction_evidence import Endpoint,scan_bam
    bam=make_bam(tmp_path)
    r=build(bam_path=str(bam),confirmed=True,sample="Fixture",bam_sample="Fixture",bam_assembly="GRCh38",settings=S)
    assert r["reads"]["status"]=="Assessed"
    profile=r["reads"]["profile"]
    assert profile["scans"][0]["result"]==scan_bam(bam,Endpoint("chr8",1001,"L"),Endpoint("chr8",3100,"R"),S)
    assert profile["totals"]["n_unique_candidate_keys_across_completed_scans"]==4
    with zipfile.ZipFile(io.BytesIO(build_report_bundle(r))) as z:
        assert json.loads(z.read("amplicon_evidence_report.json"))==r
        assert "tables/candidate_reads.tsv" in z.namelist()
        html=z.read("amplicon_evidence_report.html").decode()
        assert "Circular closure read assessment" in html
        assert "Observed_partner" in html
        assert "https://" not in html


def test_report_omits_failed_bam_counts(tmp_path):
    r=build(bam_path=str(tmp_path/"missing.bam"),confirmed=True,sample="Fixture",
            bam_sample="Fixture",bam_assembly="GRCh38",settings=S)
    assert r["reads"]["status"]=="Not_assessed" and r["reads"]["profile"] is None
    assert {x["measure"]:x["value"] for x in report_summary(r)}["Unique junction scans completed"] is None


@pytest.mark.parametrize("kw",[
    dict(bam_path="x.bam",confirmed=False,sample="X",bam_sample="X",bam_assembly="GRCh38"),
    dict(bam_path="x.bam",confirmed=True,sample="X",bam_sample="Y",bam_assembly="GRCh38"),
    dict(bam_path="x.bam",confirmed=True,sample="X",bam_sample="X",bam_assembly="GRCh37"),
    dict(annotation_files=[("x.bed","BED","Regulatory intervals")],confirmed=True,sample="X",annotation_assembly="GRCh37"),
])
def test_compatibility_guard(kw):
    with pytest.raises(ValueError):
        build(**kw)


def test_html_escapes_all_user_text():
    r=build(cycles_file="<script>alert(1)</script>")
    html=render_report_html(r)
    assert "<script>" not in html and "&lt;script&gt;" in html


def test_integrated_view_and_stale_selection(tmp_path,monkeypatch):
    at=_start_app(tmp_path,monkeypatch,"Integrated report")
    next(b for b in at.button if b.label=="Generate integrated evidence report").click().run()
    assert not at.exception and not at.error
    result=at.session_state["integrated_amplicon_snapshot"]["report"]
    assert result["provenance"]["synthetic"]
    assert result["annotations"]["status"]=="Assessed"
    assert result["reads"]["status"]=="Not_requested"
    with zipfile.ZipFile(io.BytesIO(at.session_state["integrated_amplicon_snapshot"]["bundle"])) as z:
        assert "amplicon_evidence_report.html" in z.namelist()
    at.selectbox(key="report_path_id").set_value(2).run()
    assert not any(m.label=="Reported length" for m in at.metric)


def test_all_unavailable_pairs_do_not_become_negative_evidence(tmp_path):
    bam=make_bam(tmp_path)
    r=build(c=FIXTURE_CYCLES.replace("chr8","chr9"),g=FIXTURE_GRAPH.replace("chr8","chr9"),
            bam_path=str(bam),confirmed=True,sample="Fixture",bam_sample="Fixture",bam_assembly="GRCh38",settings=S)
    assert r["reads"]["status"]=="Not_assessed"
    assert r["reads"]["profile"]["totals"]["n_endpoint_unavailable"]==1
    summary={x["measure"]:x["value"] for x in report_summary(r)}
    assert summary["Unique junction scans completed"]==0
    assert summary["Unique junctions with no candidates detected"] is None
    assert summary["Circular closure read assessment"]=="Endpoint_not_in_BAM"


def test_integrated_view_local_bam_and_annotation(tmp_path,monkeypatch):
    bam=make_bam(tmp_path)
    g=tmp_path/"fixture_graph.txt"; g.write_text(FIXTURE_GRAPH)
    c=tmp_path/"fixture_cycles.txt"; c.write_text(FIXTURE_CYCLES)
    bed=tmp_path/"feature.bed";bed.write_text("chr8\t1000\t1010\tTest\n")
    at=_start_app(tmp_path,monkeypatch,"Integrated report")
    at.radio(key="consistency_source_mode").set_value("Local paired files").run()
    at.text_input(key="consistency_cycles_local").set_value(str(c)).run()
    at.text_input(key="consistency_graph_local").set_value(str(g)).run()
    at.selectbox(key="consistency_assembly").set_value("GRCh38").run()
    at.selectbox(key="report_origin").set_value("1-based inclusive").run()
    for label,value in [("Report declared paired-input sample","Fixture"),
                       ("Report declared BAM sample","Fixture"),
                       ("Report local indexed BAM path (optional)",str(bam)),
                       ("Report local regulatory BED path (optional)",str(bed))]:
        next(x for x in at.text_input if x.label==label).set_value(value)
    next(x for x in at.selectbox if x.label=="Report annotation assembly").set_value("GRCh38")
    next(x for x in at.selectbox if x.label=="Report BAM assembly").set_value("GRCh38")
    next(x for x in at.checkbox if x.label.startswith("Confirm paired inputs")).check()
    next(x for x in at.number_input if x.label=="Report endpoint tolerance (bp)").set_value(0)
    next(x for x in at.number_input if x.label=="Report maximum query gap (bp)").set_value(10)
    next(x for x in at.number_input if x.label=="Report maximum query overlap (bp)").set_value(10)
    next(b for b in at.button if b.label=="Generate integrated evidence report").click().run()
    assert not at.exception and not at.error
    result=at.session_state["integrated_amplicon_snapshot"]["report"]
    assert result["reads"]["profile"]["totals"]["n_unique_candidate_keys_across_completed_scans"]==4
    assert len(result["annotations"]["summaries"])==1
