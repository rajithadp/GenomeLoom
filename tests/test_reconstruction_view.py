"""Generated candidate plots and optional Streamlit UI checks."""
import importlib.util
import unittest
from pathlib import Path
from genomeloom.reconstruction_engine import demo_graph,reconstruct,SearchLimits
from genomeloom.visual_style import chromosome_color


@unittest.skipUnless(importlib.util.find_spec("plotly"),"plotly unavailable")
class GeneratedPlots(unittest.TestCase):
    def test_linear_and_circular_exact_geometry(self):
        from genomeloom.reconstruction_plot import make_generated_candidate_figure
        r=reconstruct(demo_graph(),SearchLimits(4,2))
        c=r["candidates"][0]
        self.assertEqual(c["traversal_length_bp"],3500)
        f=make_generated_candidate_figure(c,circular=False)
        self.assertEqual(tuple(f.layout.xaxis.range),(0,3500))
        self.assertEqual([x.base[0] for x in f.data if x.type=="bar"],[0,1000,1700,2700])
        self.assertEqual([x.x[0] for x in f.data if x.type=="bar"],[1000,700,1000,800])
        ring=make_generated_candidate_figure(c)
        bars=[x for x in ring.data if x.type=="barpolar"]
        self.assertAlmostEqual(sum(x.width[0] for x in bars),360)
        for t in bars:
            self.assertEqual(t.marker.color,chromosome_color(t.name))
        self.assertEqual(len(bars),4)
        self.assertIn("graph candidate",ring.layout.annotations[0].text)


def test_independent_view_uses_own_graph_engine(tmp_path,monkeypatch):
    import pytest
    pytest.importorskip("streamlit")
    pytest.importorskip("pysam")
    from streamlit.testing.v1 import AppTest
    app=Path(__file__).resolve().parents[1]/"genomeloom/app.py"
    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("GENOMELOOM_ENABLE_ANALYSIS",raising=False)
    at=AppTest.from_file(str(app),default_timeout=30).run()
    at.sidebar.radio(key="workspace_mode").set_value("ecDNA analysis").run()
    at.radio(key="guided_workflow").set_value("GenomeLoom reconstruction").run()
    assert not at.error and not at.exception
    at.button(key="independent_reconstruct").click().run()
    assert not at.error and not at.exception
    assert next(m for m in at.metric if m.label=="Generated candidates").value=="3"
    assert next(m for m in at.metric if m.label=="Traversal length").value=="3,500 bp"
    assert next(m for m in at.metric if m.label=="Compatible supplied chains").value=="2"
    assert at.get("plotly_chart")
    assert at.session_state["independent_reconstruction_result"]["report"]["method"].startswith("GenomeLoom")
    at.number_input(key="independent_max_occurrences").set_value(2).run()
    assert not any(m.label=="Generated candidates" for m in at.metric)
    at.button(key="independent_reconstruct").click().run()
    assert next(m for m in at.metric if m.label=="Generated candidates").value=="2"
    assert not at.error and not at.exception
