from navigation_helpers import navigate_amplicon
from pathlib import Path
import pytest

pytest.importorskip("streamlit")
pytest.importorskip("pysam")

from test_junction_evidence import make_bam


def test_local_bam_ui(tmp_path, monkeypatch):
    from streamlit.testing.v1 import AppTest
    app = Path(__file__).resolve().parents[1] / "genomeloom" / "app.py"
    p = make_bam(tmp_path)
    monkeypatch.chdir(tmp_path)
    at = AppTest.from_file(str(app), default_timeout=30).run()
    at.sidebar.radio(key="workspace_mode").set_value("Amplicon Explorer").run()
    navigate_amplicon(at, "Breakpoint read evidence")
    assert not at.exception
    # Empty/unconfirmed input is blocked before scanning.
    next(b for b in at.button if b.label == "Inspect junction").click().run()
    assert any("confirm input compatibility" in e.value for e in at.error)
    for label, value in [("Local indexed BAM path", str(p)), ("Declared reference assembly", "Synthetic"),
                         ("Declared sample", "Fixture")]:
        next(x for x in at.text_input if x.label == label).set_value(value)
    next(x for x in at.number_input if x.label == "Position A (1-based)").set_value(1001)
    next(x for x in at.number_input if x.label == "Position B (1-based)").set_value(3100)
    next(x for x in at.number_input if x.label == "Endpoint tolerance (bp)").set_value(0)
    next(x for x in at.number_input if x.label == "Maximum query overlap (bp)").set_value(10)
    next(x for x in at.number_input if x.label == "Maximum query gap (bp)").set_value(10)
    next(x for x in at.checkbox if "I confirm" in x.label).check()
    next(b for b in at.button if b.label == "Inspect junction").click().run()
    assert not at.exception and not at.error
    assert {m.label: m.value for m in at.metric} == {
        "Candidate read keys": "4", "Partner geometry observed": "2", "SA link only": "2"
    }
    assert len(at.dataframe[1].value) == 4
    selected = at.selectbox(key="junction_evidence_selected_read")
    assert len(selected.options) == 4  # same name in two RGs remains separately selectable
    selected.set_value(("rg1", "tag_only")).run()
    assert not at.exception and not at.error
    assert "SA_reported_span" in at.dataframe[2].value["coordinate_basis"].tolist()
    at.radio(key="junction_evidence_span_view").set_value("Junction detail").run()
    at.selectbox(key="junction_evidence_flank").set_value(100).run()
    assert not at.exception and len(at.get("plotly_chart")) >= 1
    at.selectbox(key="junction_evidence_selected_read").set_value(("rg1", "reverse")).run()
    assert any("Haplotype: Conflicting" in c.value for c in at.caption)
    assert set(at.dataframe[2].value["coordinate_basis"]) == {"record_CIGAR"}
    at.run()
    assert len(at.metric) == 3
