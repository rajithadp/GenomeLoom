from navigation_helpers import navigate_amplicon
from dataclasses import replace
from pathlib import Path

import pytest

from genomeloom.amplicons import parse_cycles
from genomeloom.breakpoint_graph import DEMO_GRAPH, parse_graph
from genomeloom.graph_consistency import GraphIndex, audit_path
from genomeloom.graph_read_evidence import (
    graph_choices, graph_edge_endpoints, graph_text_sha256, junction_provenance, path_choices,
)
from genomeloom.junction_evidence import Endpoint

# Invented graph matching the direct-link BAM fixture; not a biological sample.
FIXTURE_GRAPH = """SequenceEdge: StartPosition, EndPosition, PredictedCopyCount, AverageCoverage, Size, NumberReadsMapped
sequence\tchr8:1001-\tchr8:3100+\t8\t32\t2099\t12000
BreakpointEdge: StartPosition->EndPosition, PredictedCopyCount, NumberOfReadPairs, HomologySizeIfAvailable(<0ForInsertions), Homology/InsertionSequence
discordant\tchr8:3100+->chr8:1001-\t8\t18\t0\t
"""
FIXTURE_CYCLES = "Segment\t1\tchr8\t1001\t3100\nCycle=1;Copy_count=3;Segments=1+\n"


def test_transfer_explicit_coordinate_origin_and_orientation():
    edge = graph_choices(parse_graph(FIXTURE_GRAPH).edges)[0].edge
    assert graph_edge_endpoints(edge, "1-based inclusive") == (
        Endpoint("chr8", 3100, "R"), Endpoint("chr8", 1001, "L"))
    assert graph_edge_endpoints(edge, "0-based inclusive") == (
        Endpoint("chr8", 3101, "R"), Endpoint("chr8", 1002, "L"))
    with pytest.raises(ValueError, match="origin"):
        graph_edge_endpoints(edge, "Unspecified")
    zero = replace(edge, end=replace(edge.end, position=0, token="chr8:0-"))
    with pytest.raises(ValueError):
        graph_edge_endpoints(zero, "1-based inclusive")
    assert graph_edge_endpoints(zero, "0-based inclusive")[1] == Endpoint("chr8", 1, "L")


def test_cross_chromosome_and_same_position_distinct_sides():
    graph = parse_graph(DEMO_GRAPH)
    edge = graph_choices(graph.edges)[0].edge
    assert graph_edge_endpoints(edge, "1-based inclusive") == (
        Endpoint("chr11", 1209999, "R"), Endpoint("chr8", 2000000, "L"))
    edge = replace(edge, end=replace(edge.start, side="-", token="chr11:1209999-"))
    assert graph_edge_endpoints(edge, "1-based inclusive") == (
        Endpoint("chr11", 1209999, "R"), Endpoint("chr11", 1209999, "L"))


def test_reject_unsupported_edges_and_keep_parallel_rows():
    graph = parse_graph(DEMO_GRAPH + "discordant\tchr8:2000000-->chr8:2000000-\t1\t2\tNone\tNone\n"
                        + "discordant\tchr11:-1-->chr8:2000000-\t1\t2\tNone\tNone\n"
                        + "discordant\tchr11:1209999+->chr8:2000000-\t5\t7\tNone\tNone\n")
    choices = graph_choices(graph.edges)
    assert len(choices) == 3
    assert choices[0].edge.line_no != choices[-1].edge.line_no
    assert graph_edge_endpoints(choices[0].edge, "1-based inclusive") == graph_edge_endpoints(
        choices[-1].edge, "1-based inclusive")
    for e in graph.edges:
        if e not in [c.edge for c in choices]:
            with pytest.raises(ValueError, match="discordant internal"):
                graph_edge_endpoints(e, "1-based inclusive")


def test_path_occurrences_and_graph_provenance():
    text = FIXTURE_GRAPH + "discordant\tchr8:1001-->chr8:3100+\t2\t3\tNone\tNone\n"
    graph = parse_graph(text)
    cycles_text = FIXTURE_CYCLES.replace("Segments=1+", "Segments=1+,1+")
    path = parse_cycles(cycles_text).paths[0]
    summary, _, checks = audit_path(GraphIndex(graph), "fixture_cycles.txt", path)
    choices = path_choices(graph.edges, checks)
    assert len(choices) == 4
    assert [(c.check_type, c.order) for c in choices] == [
        ("Between_fragments",1), ("Between_fragments",1), ("Circular_closure",2), ("Circular_closure",2)]
    assert all(c.n_matching_edges == 2 for c in choices)
    prov = junction_provenance(choices[-1], "1-based inclusive",
                               graph_file="fixture_graph.txt", graph_digest=graph_text_sha256(text),
                               assembly="GRCh38", cycles_file="fixture_cycles.txt",
                               cycles_digest=graph_text_sha256(cycles_text),
                               path_graph_consistent=summary["graph_consistent"])
    assert prov["graph_raw_record"].endswith("\tNone\tNone")
    assert prov["path_check_type"] == "Circular_closure" and prov["path_occurrence"] == 2
    assert prov["graph_vertex_a"] == "chr8:1001-"
    assert prov["path_vertex_a"] == "chr8:3100+"
    assert prov["endpoint_a_side"] == "L"
    assert prov["path_graph_consistent"]
    assert prov["graph_text_sha256"] != graph_text_sha256(FIXTURE_GRAPH)
    assert graph_text_sha256(text) == graph_text_sha256(text)


def test_path_choice_rejects_mismatched_line_vertices():
    graph = parse_graph(FIXTURE_GRAPH)
    path = parse_cycles(FIXTURE_CYCLES).paths[0]
    _, _, checks = audit_path(GraphIndex(graph), "fixture_cycles.txt", path)
    checks[0]["vertex_a"] = "chr8:3101+"
    with pytest.raises(ValueError, match="vertices"):
        path_choices(graph.edges, checks)


def _start_app(tmp_path, monkeypatch, view):
    pytest.importorskip("streamlit")
    pytest.importorskip("pysam")
    from streamlit.testing.v1 import AppTest
    app = Path(__file__).resolve().parents[1] / "genomeloom" / "app.py"
    monkeypatch.chdir(tmp_path)
    at = AppTest.from_file(str(app), default_timeout=30).run()
    at.sidebar.radio(key="workspace_mode").set_value("Amplicon Explorer").run()
    navigate_amplicon(at, view)
    return at


def _select_junction(at, prefix, origin="1-based inclusive", choice_index=0):
    at.checkbox(key=f"{prefix}_enabled").check().run()
    assert not at.exception
    control = at.selectbox(key=f"{prefix}_choice")
    control.select_index(choice_index).run()
    assert not at.exception
    at.selectbox(key=f"{prefix}_origin").set_value(origin).run()
    assert not at.exception


def _fill_scan(at, bam, graph_sample="Fixture", assembly="GRCh38"):
    for label, value in [("Local indexed BAM path", str(bam)),
                         ("Declared reference assembly", assembly),
                         ("Declared sample", "Fixture"),
                         ("Declared graph sample", graph_sample)]:
        next(x for x in at.text_input if x.label == label).set_value(value)
    next(x for x in at.number_input if x.label == "Endpoint tolerance (bp)").set_value(0)
    next(x for x in at.number_input if x.label == "Maximum query overlap (bp)").set_value(10)
    next(x for x in at.number_input if x.label == "Maximum query gap (bp)").set_value(10)
    next(x for x in at.checkbox if "I confirm" in x.label).check()
    next(b for b in at.button if b.label == "Inspect junction").click().run()


def test_graph_evidence_ui_requires_origin_and_compatibility_and_clears_stale_result(tmp_path, monkeypatch):
    from test_junction_evidence import make_bam
    bam = make_bam(tmp_path)
    graph = tmp_path / "fixture_graph.txt"
    graph.write_text(FIXTURE_GRAPH)
    at = _start_app(tmp_path, monkeypatch, "Breakpoint graph")
    # Invented built-in demonstration must not scan a biological BAM.
    _select_junction(at, "graph_junction")
    assert any("preview endpoint transfer only" in i.value for i in at.info)
    assert not any(b.label == "Inspect junction" for b in at.button)
    at.radio(key="graph_source_mode").set_value("Local graph file").run()
    at.text_input(key="graph_local_path").set_value(str(graph)).run()
    at.selectbox(key="graph_assembly").set_value("GRCh38").run()
    _select_junction(at, "graph_junction")
    assert not any(x.label == "Position A (1-based)" for x in at.number_input)
    assert any("chr8:3,100 R" in c.value and "chr8:1,001 L" in c.value for c in at.caption)
    _fill_scan(at, bam, graph_sample="Wrong sample")
    assert any("declarations must match" in e.value for e in at.error)
    _fill_scan(at, bam, assembly="GRCh37")
    assert any("declarations must match" in e.value for e in at.error)
    _fill_scan(at, bam)
    assert not at.exception and not at.error
    result = at.session_state["graph_junction_scan_result"]
    assert result["n_supporting_read_keys"] == 4
    assert result["n_partner_geometry_observed"] == 2
    assert result["graph_junction"]["graph_line"] == 4
    assert result["graph_junction"]["graph_coordinate_origin"] == "1-based inclusive"
    assert result["graph_junction"]["declared_graph_sample"] == "Fixture"
    at.selectbox(key="graph_junction_origin").set_value("0-based inclusive").run()
    assert not any(m.label == "Candidate read keys" for m in at.metric)
    assert not next(x for x in at.checkbox if "I confirm" in x.label).value


def test_path_closure_evidence_ui_reuses_scanner_and_reports_occurrence(tmp_path, monkeypatch):
    from test_junction_evidence import make_bam
    bam = make_bam(tmp_path)
    g = tmp_path / "fixture_graph.txt"
    c = tmp_path / "fixture_cycles.txt"
    g.write_text(FIXTURE_GRAPH)
    c.write_text(FIXTURE_CYCLES)
    at = _start_app(tmp_path, monkeypatch, "Graph-to-path consistency")
    at.radio(key="consistency_source_mode").set_value("Local paired files").run()
    at.text_input(key="consistency_cycles_local").set_value(str(c)).run()
    at.text_input(key="consistency_graph_local").set_value(str(g)).run()
    at.selectbox(key="consistency_assembly").set_value("GRCh38").run()
    _select_junction(at, "path_junction")
    assert any("Circular_closure" in text for text in at.selectbox(key="path_junction_choice").options)
    _fill_scan(at, bam)
    assert not at.exception and not at.error
    result = at.session_state["path_junction_scan_result"]
    assert result["n_supporting_read_keys"] == 4
    assert result["graph_junction"]["path_check_type"] == "Circular_closure"
    assert result["graph_junction"]["path_id"] == 1
    assert result["graph_junction"]["cycles_text_sha256"] == graph_text_sha256(FIXTURE_CYCLES)
    assert result["graph_junction"]["path_graph_consistent"]
