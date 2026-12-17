from pathlib import Path

import pytest

from genomeloom.amplicons import parse_cycles
from genomeloom.breakpoint_graph import parse_graph
from genomeloom.junction_evidence import Endpoint, Settings, scan_bam
from genomeloom.path_read_evidence import plan_path_evidence, profile_path_evidence
from test_graph_read_evidence import FIXTURE_CYCLES, FIXTURE_GRAPH, _start_app
from test_junction_evidence import make_bam, S

ORIGIN = "1-based inclusive"
PARALLEL = "discordant\tchr8:1001-->chr8:3100+\t2\t3\tNone\tNone\n"
REPEATED = FIXTURE_CYCLES.replace("Segments=1+", "Segments=1+,1+")


def plan(cycles=FIXTURE_CYCLES, graph=FIXTURE_GRAPH, origin=ORIGIN):
    return plan_path_evidence(parse_graph(graph), parse_cycles(cycles).paths[0], origin)


def test_repeat_and_parallel_edges_scanned_once(tmp_path, monkeypatch):
    bam = make_bam(tmp_path)
    p = plan(REPEATED, FIXTURE_GRAPH + PARALLEL)
    a, b = p["occurrences"]
    assert a["check_type"] == "Between_fragments"
    assert b["check_type"] == "Circular_closure"
    assert a["scan_id"] == b["scan_id"] == 1
    assert a["eligible_graph_lines"] == b["eligible_graph_lines"] == [4,5]
    assert p["scans"][0]["occurrence_ids"] == [1,2]
    import genomeloom.path_read_evidence as mod
    calls = []
    def track(*args):
        calls.append(args)
        return scan_bam(*args)
    monkeypatch.setattr(mod,"scan_bam",track)
    r = profile_path_evidence(p, bam, S)
    assert len(calls) == 1
    assert r["totals"]["n_eligible_occurrences"] == 2
    assert r["totals"]["n_unique_junctions"] == 1
    assert r["totals"]["n_unique_candidate_keys_across_completed_scans"] == 4
    assert r["totals"]["n_unique_observed_partner_keys_across_completed_scans"] == 2
    manual = scan_bam(bam, Endpoint("chr8",1001,"L"), Endpoint("chr8",3100,"R"), S)
    assert r["scans"][0]["result"] == manual
    assert all(x["n_candidate_read_keys"] == 4 for x in r["occurrences"])
    assert all(x["evidence_status"] == "Observed_partner" for x in r["occurrences"])


def test_sources_and_concordant_and_missing_retained():
    g = FIXTURE_GRAPH.replace("discordant", "concordant")
    r = plan(graph=g)
    assert r["occurrences"][0]["plan_status"] == "No_selectable_discordant_edge"
    assert not r["scans"]
    r = plan(graph=FIXTURE_GRAPH.rsplit("discordant",1)[0])
    assert r["occurrences"][0]["plan_status"] == "Graph_check_not_present"
    assert not r["scans"] and not r["path_summary"]["graph_consistent"]
    c = FIXTURE_CYCLES.replace("Segments=1+", "Segments=0+,1+,0-")
    g += ("source\tchr8:-1-->chr8:1001-\t1\t1\tNone\tNone\n"
          "source\tchr8:-1-->chr8:3100+\t1\t1\tNone\tNone\n")
    r = plan(c, g)
    assert [x["plan_status"] for x in r["occurrences"]] == ["External_source","External_source"]


def test_identical_oriented_and_origin_rejection():
    c = FIXTURE_CYCLES.replace("Segments=1+", "Segments=0+,1+,1-,0-")
    g = FIXTURE_GRAPH + "discordant\tchr8:3100+->chr8:3100+\t1\t1\tNone\tNone\n"
    r = plan(c,g)
    assert r["occurrences"][0]["plan_status"] == "Identical_oriented_endpoints"
    g = FIXTURE_GRAPH.replace("1001","0")
    c = FIXTURE_CYCLES.replace("1001","0")
    assert plan(c,g)["occurrences"][0]["plan_status"] == "Invalid_coordinate_for_origin"
    assert plan(c,g,"0-based inclusive")["scans"][0]["endpoint_A"]["pos1"] == 1
    with pytest.raises(ValueError,match="origin"):
        plan(origin="Unspecified")


def test_tiled_checks_get_distinct_occurrence_ids():
    from genomeloom.consistency_view import DEMO_PAIRED_CYCLES, DEMO_PAIRED_GRAPH
    r = plan(DEMO_PAIRED_CYCLES,DEMO_PAIRED_GRAPH)
    assert [x["occurrence_id"] for x in r["occurrences"]] == list(range(1,len(r["occurrences"])+1))
    assert any(x["check_type"]=="Within_tiled_fragment" for x in r["occurrences"])
    assert any(x["check_type"]=="Circular_closure" for x in r["occurrences"])


def test_no_coverage_is_completed_not_failed(tmp_path):
    p = plan(FIXTURE_CYCLES.replace("1001","7001").replace("3100","9000"),
             FIXTURE_GRAPH.replace("1001","7001").replace("3100","9000"))
    r = profile_path_evidence(p,make_bam(tmp_path),S)
    scan = r["scans"][0]
    assert scan["scan_status"]=="Completed"
    assert scan["coverage_status"]=="At_least_one_window_no_mapped_records"
    assert scan["n_candidate_read_keys"]==0 and scan["evidence_status"]=="No_candidate_detected"


def test_missing_contig_is_null_not_zero(tmp_path):
    p = plan(FIXTURE_CYCLES.replace("chr8","chr9"),FIXTURE_GRAPH.replace("chr8","chr9"))
    r = profile_path_evidence(p,make_bam(tmp_path),S)
    assert r["totals"]["n_endpoint_unavailable"] == 1
    assert r["occurrences"][0]["n_candidate_read_keys"] is None
    assert r["scans"][0]["scan_status"]=="Endpoint_not_in_BAM"


def test_failed_window_limit_and_global_input_guard(tmp_path):
    from dataclasses import replace
    p=plan()
    bam=make_bam(tmp_path)
    r=profile_path_evidence(p,bam,replace(S,max_records_per_window=1))
    assert r["totals"]["n_failed"]==1 and r["scans"][0]["result"] is None
    assert r["occurrences"][0]["n_candidate_read_keys"] is None
    with pytest.raises(ValueError, match="indexed BAM"):
        profile_path_evidence(p,tmp_path/"absent.bam",S)
    with pytest.raises(ValueError, match="limit"):
        profile_path_evidence(p,bam,S,max_unique_junctions=0)


def test_multiple_junctions_budget_and_distinct_read_union(tmp_path, monkeypatch):
    # A second pair traversed in the same path; compare against manual scans.
    c=FIXTURE_CYCLES.replace("Cycle=1","Segment\t2\tchr8\t7001\t9000\nCycle=1").replace("Segments=1+","Segments=1+,2+")
    g=FIXTURE_GRAPH.replace("BreakpointEdge:", "sequence\tchr8:7001-\tchr8:9000+\t1\t1\t1999\t1\nBreakpointEdge:")
    g+=("discordant\tchr8:3100+->chr8:7001-\t1\t1\tNone\tNone\n"
        "discordant\tchr8:9000+->chr8:1001-\t1\t1\tNone\tNone\n")
    p=plan(c,g)
    assert len(p["scans"])==2
    bam=make_bam(tmp_path)
    import genomeloom.path_read_evidence as mod
    calls=[]
    def track(*args):
        calls.append(args)
        return scan_bam(*args)
    monkeypatch.setattr(mod,"scan_bam",track)
    with pytest.raises(ValueError,match="no scans performed"):
        profile_path_evidence(p,bam,S,max_unique_junctions=1)
    assert not calls
    r=profile_path_evidence(p,bam,S)
    assert len(calls)==2
    assert r["totals"]["n_completed"]==2
    for x in r["scans"]:
        assert x["result"]==scan_bam(bam,Endpoint(**x["endpoint_A"]),Endpoint(**x["endpoint_B"]),S)


def test_path_profile_ui(tmp_path, monkeypatch):
    bam=make_bam(tmp_path)
    g=tmp_path/"fixture_graph.txt"
    c=tmp_path/"fixture_cycles.txt"
    g.write_text(FIXTURE_GRAPH+PARALLEL)
    c.write_text(REPEATED)
    at=_start_app(tmp_path,monkeypatch,"Graph-to-path consistency")
    at.checkbox(key="path_profile_enabled").check().run()
    at.selectbox(key="path_profile_origin").set_value(ORIGIN).run()
    assert any("preview the scan plan only" in i.value for i in at.info)
    at.radio(key="consistency_source_mode").set_value("Local paired files").run()
    at.text_input(key="consistency_cycles_local").set_value(str(c)).run()
    at.text_input(key="consistency_graph_local").set_value(str(g)).run()
    at.selectbox(key="consistency_assembly").set_value("GRCh38").run()
    assert not at.exception
    for label,value in [("Path profile local indexed BAM path",str(bam)),
                        ("Path profile declared paired-input sample","Fixture"),
                        ("Path profile declared BAM sample","Fixture")]:
        next(x for x in at.text_input if x.label==label).set_value(value)
    next(x for x in at.selectbox if x.label=="Path profile BAM assembly").set_value("GRCh38")
    next(x for x in at.number_input if x.label=="Profile endpoint tolerance (bp)").set_value(0)
    next(x for x in at.number_input if x.label=="Profile maximum query gap (bp)").set_value(10)
    next(x for x in at.number_input if x.label=="Profile maximum query overlap (bp)").set_value(10)
    next(b for b in at.button if b.label=="Run path-wide evidence profile").click().run()
    assert any("Confirm input compatibility" in e.value for e in at.error)
    next(x for x in at.checkbox if x.label.startswith("Confirm paired cycles")).check()
    next(b for b in at.button if b.label=="Run path-wide evidence profile").click().run()
    assert not at.exception and not at.error
    result=at.session_state["path_profile_result"]
    assert result["totals"]["n_eligible_occurrences"]==2
    assert result["totals"]["n_unique_junctions"]==1
    assert result["scans"][0]["n_candidate_read_keys"]==4
    assert len(at.get("plotly_chart")) >= 1
    at.selectbox(key="path_profile_origin").set_value("0-based inclusive").run()
    assert not any(m.label=="Completed unique scans" for m in at.metric)
    assert not next(x for x in at.checkbox if x.label.startswith("Confirm paired cycles")).value


def test_sa_only_detected_despite_empty_partner_window(tmp_path):
    import pysam
    original = make_bam(tmp_path)
    local = tmp_path / "regional.bam"
    with pysam.AlignmentFile(original, "rb") as bam:
        with pysam.AlignmentFile(local, "wb", header=bam.header) as out:
            for r in bam.fetch():
                if r.query_name == "tag_only":
                    out.write(r)
    pysam.index(str(local))
    profile = profile_path_evidence(plan(), local, S)
    r = profile["scans"][0]
    assert r["scan_status"]=="Completed"
    assert r["coverage_status"]=="At_least_one_window_no_mapped_records"
    assert r["evidence_status"]=="SA_only"
    assert r["n_candidate_read_keys"]==r["n_SA_only"]==1
    assert r["n_partner_geometry_observed"]==0


def test_nonempty_but_ineligible_window(tmp_path):
    import pysam
    bam = make_bam(tmp_path)
    local=tmp_path/"low_quality.bam"
    with pysam.AlignmentFile(bam,"rb") as inp:
        with pysam.AlignmentFile(local,"wb",header=inp.header) as out:
            for r in inp.fetch():
                r.mapping_quality=0
                out.write(r)
    pysam.index(str(local))
    r=profile_path_evidence(plan(),local,S)["scans"][0]
    assert r["coverage_status"]=="At_least_one_window_no_eligible_records"
    assert r["evidence_status"]=="No_candidate_detected"
