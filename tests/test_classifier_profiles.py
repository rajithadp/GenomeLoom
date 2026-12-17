from hashlib import sha256
import csv
import io
import json
import zipfile

import pytest

from genomeloom.classifier_profiles import parse_profiles, match_profile_file
from genomeloom.integrated_report import build_report_bundle, report_summary
from test_integrated_report import build
from test_graph_read_evidence import FIXTURE_CYCLES, FIXTURE_GRAPH, _start_app

HEADER="sample_name\tamplicon_number\tamplicon_decomposition_class\tecDNA+\tBFB+"
ROW="Fixture\tamplicon3\tCyclic\tPositive\tPositive"
TEXT=HEADER+"\tFAN+\tecDNA_amplicons\tcustom_score\n"+ROW+"\tNone detected\t02\t1.2300\nOther\tamplicon3\tLinear\tNone detected\tNone detected\t\t0\tNA\n"


def save(tmp_path,text=TEXT):
    p=tmp_path/"invented_amplicon_classification_profiles.tsv"
    p.write_bytes(text.encode("utf-8"))
    return p


def match(p,**kwargs):
    opts=dict(sample="Fixture",amplicon_number="amplicon3",assembly="GRCh38")
    opts.update(kwargs)
    return match_profile_file(p,**opts)


def report(p,**kwargs):
    opts=dict(classifier_file=p,classifier_amplicon="amplicon3",classifier_assembly="GRCh38",
              classifier_version="declared test version",classifier_confirmed=True,sample="Fixture",origin=None)
    opts.update(kwargs)
    return build(**opts)


def test_values_and_hash_preserved(tmp_path):
    p=save(tmp_path,"\ufeff"+TEXT.replace("\n","\r\n"))
    r=match(p)
    assert r["status"]=="Matched" and r["n_records"]==2 and r["n_matches"]==1
    assert r["source_line"]==2 and r["raw_file_sha256"]==sha256(p.read_bytes()).hexdigest()
    assert r["bytes"]==p.stat().st_size
    assert list(r["reported_row"])==r["columns"]
    assert r["reported_row"]==dict(zip(TEXT.splitlines()[0].split("\t"),TEXT.splitlines()[1].split("\t")))
    assert r["reported_row"]["ecDNA+"]==r["reported_row"]["BFB+"]=="Positive"
    assert not r["warnings"]


@pytest.mark.parametrize("kwargs",[dict(sample="fixture"),dict(sample="missing"),dict(amplicon_number="3"),dict(amplicon_number="amplicon03"),dict(amplicon_number="amplicon1")])
def test_exact_matching(tmp_path,kwargs):
    r=match(save(tmp_path),**kwargs)
    assert r["status"]=="No_matching_record" and r["n_matches"]==0 and r["reported_row"] is None


def test_duplicate_ambiguous_even_if_identical(tmp_path):
    p=save(tmp_path,HEADER+"\n"+ROW+"\n"+ROW+"\n")
    r=match(p)
    assert r["status"]=="Ambiguous_match" and r["n_matches"]==2 and r["reported_row"] is None


@pytest.mark.parametrize("text",["", "sample_name\tamplicon_number\nFixture\tamplicon3\n",
    HEADER+"\tecDNA+\n",HEADER+"\t\n",HEADER+"\n"+ROW+"\tExtra\n",
    HEADER+"\nFixture\tamplicon3\tCyclic\tPositive\n",
    HEADER+"\n\tamplicon3\tCyclic\tPositive\tPositive\n",
    HEADER+"\nFixture\t\tCyclic\tPositive\tPositive\n"])
def test_malformed_table(tmp_path,text):
    with pytest.raises(ValueError):
        parse_profiles(text)
    r=match(save(tmp_path,text))
    assert r["status"]=="Not_assessed" and r["error"] and r["reported_row"] is None


def test_header_only_and_missing_file(tmp_path):
    r=match(save(tmp_path,HEADER+"\n"))
    assert r["status"]=="No_matching_record" and r["n_records"]==0
    assert match(tmp_path/"absent.tsv")["status"]=="Not_assessed"


def test_legacy_and_unknown_values_preserved(tmp_path):
    p=save(tmp_path,HEADER+"\tecDNA_amplicons\nFixture\tamplicon3\tFuture class\tNA\t\t\n")
    r=match(p)
    assert r["status"]=="Matched"
    assert r["reported_row"]["ecDNA+"]=="NA" and r["reported_row"]["BFB+"]==""
    assert r["reported_row"]["ecDNA_amplicons"]==""
    assert "FAN+" not in r["reported_row"] and len(r["warnings"])==3
    r=match(save(tmp_path,HEADER+"\nFixture\tamplicon3\tCyclic\tNone detected\tPositive\n"))
    assert r["reported_row"]["ecDNA+"]=="None detected"
    assert r["reported_row"]["BFB+"]=="Positive"


@pytest.mark.parametrize("kw",[dict(classifier_confirmed=False),dict(classifier_assembly="GRCh37"),
                              dict(classifier_amplicon=""),dict(sample=""),dict(assembly="Synthetic",classifier_assembly="Synthetic")])
def test_required_attestation_and_assembly(tmp_path,kw):
    with pytest.raises(ValueError,match="External classifier import"):
        report(save(tmp_path),**kw)


def test_report_scope_export_and_no_path_assignment(tmp_path):
    p=save(tmp_path)
    r=report(p)
    assert r["schema_version"]==2
    assert r["classifier"]["pairing_confirmed"] is True
    assert r["classifier"]["declared_classifier_version"]=="declared test version"
    assert r["classifier"]["reported_row"]["ecDNA+"]=="Positive"
    baseline=build(origin=None,sample="Fixture")
    for key in ("structure","flow","annotations","reads","selected_path","reconstruction"):
        assert r[key]==baseline[key]
    assert baseline["classifier"]["status"]=="Not_requested"
    with zipfile.ZipFile(io.BytesIO(build_report_bundle(r))) as z:
        assert json.loads(z.read("amplicon_evidence_report.json"))==r
        rows=list(csv.DictReader(io.StringIO(z.read("tables/classifier_reported_row.tsv").decode()),delimiter="\t"))
        assert rows==[r["classifier"]["reported_row"]]
        assert "tables/classifier_provenance.tsv" in z.namelist()
        html=z.read("amplicon_evidence_report.html").decode()
        assert "External classifier reported fields (amplicon level)" in html
        assert "Other" not in html
    assert {q["measure"]:q["value"] for q in report_summary(r)}["Classifier-reported ecDNA+ (amplicon)"]=="Positive"


def test_pathless_and_missing_or_ambiguous_match(tmp_path):
    p=save(tmp_path)
    r=report(p,c="Interval\t1\tchr8\t1001\t3100\n",path_id=None)
    assert r["selected_path"] is None and r["classifier"]["status"]=="Matched"
    r=report(p,classifier_amplicon="amplicon9")
    assert r["classifier"]["status"]=="No_matching_record"
    assert {x["measure"]:x["value"] for x in report_summary(r)}["Classifier-reported ecDNA+ (amplicon)"] is None
    with zipfile.ZipFile(io.BytesIO(build_report_bundle(r))) as z:
        assert "tables/classifier_reported_row.tsv" not in z.namelist()


def test_imported_text_is_escaped_in_html(tmp_path):
    p=save(tmp_path,TEXT.replace("1.2300","<script>alert(1)</script>"))
    r=report(p)
    with zipfile.ZipFile(io.BytesIO(build_report_bundle(r))) as z:
        html=z.read("amplicon_evidence_report.html").decode()
        assert "<script>" not in html and "&lt;script&gt;" in html


def test_report_ui_import_no_origin_needed(tmp_path,monkeypatch):
    p=save(tmp_path)
    c=tmp_path/"invented_cycles.txt"; c.write_text(FIXTURE_CYCLES)
    g=tmp_path/"invented_graph.txt"; g.write_text(FIXTURE_GRAPH)
    at=_start_app(tmp_path,monkeypatch,"Integrated report")
    at.radio(key="consistency_source_mode").set_value("Local paired files").run()
    at.text_input(key="consistency_cycles_local").set_value(str(c)).run()
    at.text_input(key="consistency_graph_local").set_value(str(g)).run()
    at.selectbox(key="consistency_assembly").set_value("GRCh38").run()
    for label,value in [("Report declared paired-input sample","Fixture"),
                       ("Report local classification profile TSV path",str(p)),
                       ("Report classifier amplicon_number","amplicon3")]:
        next(x for x in at.text_input if x.label==label).set_value(value)
    next(x for x in at.selectbox if x.label=="Report classifier assembly").set_value("GRCh38")
    next(x for x in at.checkbox if x.label.startswith("Confirm classifier used")).check()
    next(b for b in at.button if b.label=="Generate integrated evidence report").click().run()
    assert not at.exception and not at.error
    result=at.session_state["integrated_amplicon_snapshot"]["report"]
    assert result["classifier"]["status"]=="Matched"
    assert result["classifier"]["reported_row"]["ecDNA+"]=="Positive"
    assert result["provenance"]["coordinate_origin"] is None
