import pytest

from genomeloom.amplicons import parse_cycles
from genomeloom.breakpoint_graph import DEMO_GRAPH, parse_graph
from genomeloom.graph_consistency import GraphIndex, audit_path

DEFS = ("Segment\t1\tchr11\t1000000\t1119999\n"
        "Segment\t2\tchr11\t1120000\t1209999\n"
        "Segment\t3\tchr8\t2000000\t2159999\n"
        "Segment\t4\tchr11\t1000000\t1209999\n"
        "Segment\t5\tchr11\t1000010\t1119999\n")


def path(tokens):
    return parse_cycles(DEFS + f"Cycle=1;Copy_count=3;Segments={tokens}").paths[0]


@pytest.mark.parametrize("tokens,tiled", [
    ("1+,2+,3+",0), ("3-,2-,1-",0),
    ("4+,3+",1), ("3-,4-",1),
    ("1+,2+,3+,1+,2+,3+",0),
])
def test_consistent_oriented_cyclic_paths(tokens,tiled):
    result, fragments, junctions = audit_path(GraphIndex(parse_graph(DEMO_GRAPH)), "fixture", path(tokens))
    assert result["graph_consistent"]
    assert result["tiled_fragments"] == tiled
    assert len(fragments) == len(tokens.split(","))
    assert sum(j["check_type"]=="Circular_closure" for j in junctions)==1
    assert all(j["status"]=="Present" for j in junctions)


@pytest.mark.parametrize("tokens,missing", [
    ("0+,1+,0-", "Linear_end_source"),
    ("0+,1-,0-", "Linear_start_source"),
    ("1+,3+", "Between_fragments"),
    ("1+,2-", "Between_fragments"),
])
def test_missing_or_wrong_orientation(tokens,missing):
    result, _, junctions = audit_path(GraphIndex(parse_graph(DEMO_GRAPH)), "fixture", path(tokens))
    assert not result["graph_consistent"]
    assert any(j["status"]!="Present" and j["check_type"]==missing for j in junctions)


def test_missing_fragment_boundary_is_not_clipped():
    result, f, j = audit_path(GraphIndex(parse_graph(DEMO_GRAPH)), "fixture", path("5+,2+,3+"))
    assert not result["sequence_mapping_pass"]
    assert f[0]["mapping_status"]=="Missing_boundary"
    assert any(r["status"]=="Endpoint_missing" for r in j)


def test_tiled_fragment_requires_internal_junction():
    no_concordant = "\n".join(line for line in DEMO_GRAPH.splitlines()
                              if not line.startswith("concordant\t"))
    result, f, j = audit_path(GraphIndex(parse_graph(no_concordant)), "fixture", path("4+,3+"))
    assert result["sequence_mapping_pass"]
    assert not result["junction_existence_pass"]
    assert f[0]["mapping_status"]=="Tiled"
    assert any(r["status"]=="Junction_missing" and r["check_type"]=="Within_tiled_fragment" for r in j)


def test_parallel_junctions_preserved_without_unique_assignment():
    duplicate = next(line for line in DEMO_GRAPH.splitlines()
                     if line.startswith("discordant\tchr8:2159999+"))
    result, _, j = audit_path(GraphIndex(parse_graph(DEMO_GRAPH+duplicate+"\n")), "fixture", path("4+,3+"))
    assert result["graph_consistent"] and result["ambiguous_edge_matches"]==1
    closure = next(x for x in j if x["check_type"]=="Circular_closure")
    assert closure["n_matching_edges"]==2
    assert len(closure["candidate_graph_lines"].split(";"))==2


def test_duplicate_sequence_edges_not_arbitrarily_selected():
    duplicate = next(line for line in DEMO_GRAPH.splitlines() if line.startswith("sequence\t"))
    text = DEMO_GRAPH.replace("BreakpointEdge:", duplicate+"\nBreakpointEdge:")
    result, f, _ = audit_path(GraphIndex(parse_graph(text)), "fixture", path("1+,2+,3+"))
    assert not result["graph_consistent"]
    assert f[0]["mapping_status"]=="Ambiguous_tiling"


def test_reversed_tiling_reports_reverse_order():
    index = GraphIndex(parse_graph(DEMO_GRAPH))
    _, fwd, _ = audit_path(index,"fixture",path("4+,3+"))
    _, rev, _ = audit_path(index,"fixture",path("3-,4-"))
    assert fwd[0]["graph_sequence_lines"].split(";") == list(reversed(rev[1]["graph_sequence_lines"].split(";")))


def test_both_linear_source_connections():
    g = parse_graph(DEMO_GRAPH+"source\tchr8:-1-->chr8:2159999+\t2\t0.0001\tNone\tNone\n")
    for tokens in ("0+,4+,3+,0-","0+,3-,4-,0-"):
        result, _, j = audit_path(GraphIndex(g), "fixture", path(tokens))
        assert result["graph_consistent"]
        assert sum(r["check_type"].startswith("Linear_") for r in j)==2
