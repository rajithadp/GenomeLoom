"""Conservative detailed-record graph and tiny indexed BAM regressions."""
from dataclasses import replace
import importlib.util
from pathlib import Path
import tempfile
import unittest

from genomeloom.bam_reconstruction import (
    Region, EvidenceSettings, parse_regions, build_graph_from_records, build_graph_from_bam,
    observed_record, _block_spans,
)
from genomeloom.junction_evidence import alignment_from_cigar
from validation.validate_bam_reconstruction import REGIONS, validate, fixture_records, create_fixture_bam


def build(rows,settings=EvidenceSettings(),**kwargs):
    return build_graph_from_records(rows,REGIONS,sample="Invented",assembly="Synthetic",settings=settings,**kwargs)


class RegionalGraphTests(unittest.TestCase):
    def test_synthetic_validation(self):
        _,checks=validate(records_only=True)
        self.assertEqual(len(checks),15)

    def test_duplicate_fetch_geometry_does_not_inflate(self):
        rows=fixture_records()
        a=build(rows)
        b=build(rows+rows)
        for key in ("graph","segment_depth","junction_evidence","chain_evidence"):
            self.assertEqual(a[key],b[key])

    def test_conflicting_primary_duplicate_blocks_key(self):
        rows=fixture_records()
        result=build(rows+[replace(rows[0],primary=not rows[0].primary)])
        self.assertEqual(result["diagnostics"]["conflicting_duplicate_geometries"],1)
        self.assertEqual(result["diagnostics"]["accepted_variant_links"],1)

    def test_sa_only_and_nonreciprocal_never_form_variant(self):
        rows=fixture_records()
        no_sa=[replace(r,sa_geometries=frozenset()) for r in rows]
        result=build(no_sa)
        self.assertFalse(result["graph"]["junctions"])
        self.assertEqual(result["diagnostics"]["read_keys_no_reciprocal_SA_geometry"],5)
        result=build([r for r in rows if r.primary])
        self.assertFalse(result["graph"]["junctions"])

    def test_low_mapq_and_external_blocking(self):
        rows=fixture_records()
        r=rows[0]
        changed=[replace(r,alignment=replace(r.alignment,mapq=255))]+rows[1:]
        self.assertEqual(build(changed)["diagnostics"]["accepted_variant_links"],1)
        self.assertEqual(build(rows,blocked_keys=[r.read_key])["diagnostics"]["accepted_variant_links"],1)

    def test_reference_anchor_requires_contiguous_aligned_bases(self):
        settings=EvidenceSettings(reference_anchor=51)
        a=alignment_from_cigar("chr8",1001,"+","100M1I100M",60)
        r=observed_record(("R","interrupted"),a,True,"",settings)
        self.assertEqual(r.matched_blocks,((1000,1100),(1100,1200)))
        self.assertEqual(r.alignment.aligned_bases,200)
        self.assertFalse(_block_spans(r.matched_blocks,1100,20))
        # Keep supported cuts but raise reference anchors above available span.
        ev=build(fixture_records(),EvidenceSettings(reference_anchor=101))
        self.assertFalse(any(j["kind"]=="reference" for j in ev["graph"]["junctions"]))
        self.assertFalse(any(c["n_transitions"]==3 for c in ev["chain_evidence"]))

    def test_exact_coordinates_not_merged(self):
        ev=build(fixture_records(),EvidenceSettings(min_variant_read_keys=1))
        self.assertEqual(ev["diagnostics"]["accepted_variant_links"],4)
        self.assertEqual(len(ev["below_threshold_variant_links"]),0)

    def test_region_and_record_limits_fail_closed(self):
        self.assertEqual(parse_regions("chr8:1000-1200\nchr11:2000-2100"),tuple(sorted(REGIONS)))
        for s in ("","chr8:1-1","chr8:0-100\nchr8:100-200","chr8:0-5000001","chr8:1,000-2,000"):
            with self.subTest(s=s),self.assertRaises(ValueError):
                parse_regions(s)
        with self.assertRaises(ValueError):
            build(fixture_records(),EvidenceSettings(max_fetched_records=1))

    def test_confirmation_required_before_io(self):
        with self.assertRaisesRegex(ValueError,"Confirm"):
            build_graph_from_bam("absent.bam",REGIONS,sample="Invented",assembly="Synthetic")


@unittest.skipUnless(importlib.util.find_spec("pysam"),"pysam unavailable")
class RegionalBamTests(unittest.TestCase):
    def test_indexed_bam_replays_actual_records(self):
        with tempfile.TemporaryDirectory() as tmp:
            report,checks=validate(Path(tmp))
            self.assertEqual(len(checks),24)
            self.assertEqual(report["n_candidates"],3)

    def test_invalid_reference_and_fetch_cap(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=create_fixture_bam(Path(tmp)/"invented.bam")
            kw=dict(sample="Invented",assembly="Synthetic",confirmed=True)
            with self.assertRaisesRegex(ValueError,"reference dictionary"):
                build_graph_from_bam(path,[Region("chrUnknown",0,100)],**kw)
            with self.assertRaisesRegex(ValueError,"fetch record budget"):
                build_graph_from_bam(path,REGIONS,settings=EvidenceSettings(max_fetched_records=1),**kw)


def test_regional_view_requires_local_opt_in(tmp_path,monkeypatch):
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
    at.radio(key="independent_input_mode").set_value("Build from indexed BAM").run()
    assert not at.error and not at.exception
    assert not any(b.key=="regional_bam_run" for b in at.button)
    monkeypatch.setenv("GENOMELOOM_ENABLE_ANALYSIS","1")
    path=create_fixture_bam(tmp_path/"invented.bam")
    at.run()
    at.text_input(key="regional_bam_path").set_value(str(path))
    at.text_input(key="regional_bam_sample").set_value("Invented")
    at.selectbox(key="regional_bam_assembly").set_value("Synthetic")
    at.text_area(key="regional_bam_regions").set_value("chr8:1000-1200\nchr11:2000-2100")
    at.checkbox(key="regional_bam_confirm").set_value(True)
    at.number_input(key="regional_max_occurrences").set_value(4)
    at.number_input(key="regional_max_repeat").set_value(2)
    at.run()
    at.button(key="regional_bam_run").click().run()
    assert not at.error and not at.exception
    assert next(m for m in at.metric if m.label=="Generated candidates").value=="3"
    assert next(m for m in at.metric if m.label=="Accepted variant links").value=="3"
    assert at.get("plotly_chart")
    at.number_input(key="regional_breakpoint_tolerance").set_value(5).run()
    assert not any(m.label=="Generated candidates" for m in at.metric)
    at.button(key="regional_bam_run").click().run()
    assert not at.error and not at.exception
    grouped=at.session_state["regional_bam_reconstruction_result"]["report"]["bam_evidence"]
    assert grouped["breakpoint_clustering"]["tolerance_bp"]==5
    # Editing a region invalidates the displayed snapshot without rerunning.
    at.text_area(key="regional_bam_regions").set_value("chr8:1000-1200").run()
    assert not any(m.label=="Generated candidates" for m in at.metric)
