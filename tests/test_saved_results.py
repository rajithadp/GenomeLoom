"""Offline candidate graph replay and saved-archive UI regressions."""
import io
import json
from pathlib import Path
import zipfile

import pytest

from genomeloom.bam_reconstruction import (
    EvidenceSettings, build_graph_from_records, reconstruct_regional_evidence,
)
from genomeloom.reconstruction_engine import SearchLimits, demo_graph, reconstruct
from genomeloom.saved_results import list_reports, load_report, selection_token
from validation.validate_bam_reconstruction import REGIONS, fixture_records


def encoded(report):
    return json.dumps(report, allow_nan=False).encode()


def archive(*members):
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for name, value in members:
            z.writestr(name, value)
    return buf.getvalue()


def regional(tolerance=0):
    ev = build_graph_from_records(
        fixture_records(), REGIONS, sample="Invented", assembly="Synthetic",
        settings=EvidenceSettings(breakpoint_tolerance_bp=tolerance),
        source={"input_stamps": {"bam": {"path": "/not-mounted/input.bam"},
                                 "bai": {"path": "/not-mounted/input.bam.bai"}}},
    )
    return reconstruct_regional_evidence(ev, SearchLimits(4, 2))


def test_json_roundtrip_prepared_graph():
    report = reconstruct(demo_graph(), SearchLimits(4, 2))
    raw = encoded(report)
    assert list_reports(raw, is_zip=False) == [None]
    assert load_report(raw) == report


def test_regional_archive_scenario_selection_without_bam():
    exact, clustered = regional(), regional(5)
    raw = archive(("reports/expanded_report_5bp.json", encoded(clustered)),
                  ("reports/depth_10kb.tsv", b"not needed"),
                  ("reports/adaptive_discovery.json", b"not a candidate report"),
                  ("reports/expanded_report_0bp.json", encoded(exact)))
    members = list_reports(raw, is_zip=True)
    assert members == ["reports/expanded_report_0bp.json", "reports/expanded_report_5bp.json"]
    assert load_report(raw, members[0]) == exact
    assert load_report(raw, members[1]) == clustered
    assert selection_token(raw, members[0]) != selection_token(raw, members[1])
    with pytest.raises(ValueError, match="member not found"):
        load_report(raw, "reports/adaptive_discovery.json")


@pytest.mark.parametrize("key", ["graph_sha256", "candidates", "search", "chain_comparison", "input_counts"])
def test_tampered_graph_or_report_fails_replay(key):
    report = regional()
    report[key] = None
    with pytest.raises(ValueError, match="exact graph replay"):
        load_report(encoded(report))


@pytest.mark.parametrize("key,field,value", [
    ("segment_depth", "mean_matched_alignment_depth", 999),
    ("junction_evidence", "n_distinct_read_keys", -1),
    ("junction_evidence", "boundary_a", ["chr8", 0, "R"]),
    ("chain_evidence", "n_transitions", 0),
])
def test_inconsistent_saved_evidence_rejected(key, field, value):
    report = regional()
    report["bam_evidence"][key][0][field] = value
    with pytest.raises(ValueError):
        load_report(encoded(report))


def test_archive_scenario_label_cannot_disagree_with_saved_settings():
    raw = archive(("expanded_report_5bp.json", encoded(regional())))
    with pytest.raises(ValueError, match="scenario name"):
        load_report(raw, "expanded_report_5bp.json")


@pytest.mark.parametrize("name", ["../report_0bp.json", "/report_0bp.json",
                                  "C:/report_0bp.json", "a\\report_0bp.json"])
def test_unsafe_archive_paths_rejected(name):
    with pytest.raises(ValueError, match="Unsafe archive"):
        list_reports(archive((name, b"{}")), is_zip=True)


def test_archive_constraints(monkeypatch):
    from genomeloom import saved_results as mod
    with pytest.warns(UserWarning, match="Duplicate name"):
        raw = archive(("report_0bp.json", b"{}"), ("report_0bp.json", b"{}"))
    with pytest.raises(ValueError, match="Duplicate archive"):
        list_reports(raw, is_zip=True)
    with pytest.raises(ValueError, match="No supported"):
        list_reports(archive(("discovery.json", b"{}")), is_zip=True)
    with pytest.raises(ValueError, match="Invalid ZIP"):
        list_reports(b"not zip", is_zip=True)
    monkeypatch.setattr(mod, "MAX_REPORT_BYTES", 10)
    with pytest.raises(ValueError, match="32 MiB"):
        list_reports(archive(("report_0bp.json", b"x" * 11)), is_zip=True)
    with pytest.raises(ValueError, match="32 MiB"):
        load_report(b"x" * 11)


@pytest.mark.parametrize("raw", [b'{"a":1,"a":2}', b'{"a":NaN}', b'{"a":1e999}',
                                  b'[]', b'{}', b'\xff'])
def test_invalid_json_rejected(raw):
    with pytest.raises(ValueError):
        load_report(raw)


def test_saved_result_ui(tmp_path, monkeypatch):
    pytest.importorskip("streamlit")
    pytest.importorskip("pysam")
    from streamlit.testing.v1 import AppTest
    from genomeloom import bam_reconstruction
    def forbidden(*args, **kwargs):
        raise AssertionError("Offline viewer must never open sequencing inputs")
    monkeypatch.setattr(bam_reconstruction, "reconstruct_bam_regions", forbidden)
    monkeypatch.setattr(bam_reconstruction, "read_bam_evidence_records", forbidden)
    monkeypatch.setattr(bam_reconstruction, "_same_inputs", forbidden)
    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("GENOMELOOM_ENABLE_ANALYSIS", raising=False)
    app = Path(__file__).resolve().parents[1] / "genomeloom/app.py"
    at = AppTest.from_file(str(app), default_timeout=30).run()
    at.sidebar.radio(key="workspace_mode").set_value("ecDNA analysis").run()
    at.radio(key="guided_workflow").set_value("Open saved GenomeLoom results").run()
    assert not at.error and not at.exception
    assert not any(b.key == "automatic_run" for b in at.button)
    assert at.get("file_uploader")
    uploader = at.get("file_uploader")[0]
    if not hasattr(uploader, "upload"):
        pytest.skip("This Streamlit version cannot simulate file uploads")
    report = regional()
    raw = archive(("report_0bp.json", encoded(report)),
                  ("report_5bp.json", encoded(regional(5))))
    uploader.upload("results.zip", raw, "application/zip").run()
    at.button(key="saved_genomeloom_open").click().run()
    assert not at.error and not at.exception
    assert any("Saved candidate graph replay passed" in s.value for s in at.success)
    assert next(m for m in at.metric if m.label == "Generated candidates").value == str(report["n_candidates"])
    assert at.get("plotly_chart")
    layout = next(r for r in at.radio if r.label == "Architecture")
    layout.set_value("Linear").run()
    assert not at.error and not at.exception and at.get("plotly_chart")
    next(s for s in at.selectbox if s.label == "Saved reconstruction scenario").set_value("report_5bp.json").run()
    assert not any(m.label == "Generated candidates" for m in at.metric)
    at.button(key="saved_genomeloom_open").click().run()
    assert not at.error and not at.exception and at.get("plotly_chart")
    assert any("5 bp" in x.value for x in at.caption)
