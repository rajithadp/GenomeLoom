import pytest

from genomeloom.breakpoint_graph import (
    DEMO_GRAPH, BreakpointEdge, SequenceEdge, edge_rows, parse_graph,
)

S = "SequenceEdge: StartPosition, EndPosition, PredictedCopyCount, AverageCoverage, Size, NumberReadsMapped"
B = "BreakpointEdge: StartPosition->EndPosition, PredictedCopyCount, NumberOfReadPairs, HomologySizeIfAvailable(<0ForInsertions), Homology/InsertionSequence"
SEQ = "sequence\tchr11:100-\tchr11:199+\t4.5\t20\t99\t123"


def test_graph_preserves_all_reported_fields_and_order():
    g = parse_graph(DEMO_GRAPH, assembly="GRCh37")
    assert len(g.sequence_edges) == 3
    assert len(g.breakpoint_edges) == 4
    assert g.assembly == "GRCh37"
    e = g.sequence_edges[0]
    assert isinstance(e, SequenceEdge)
    assert e.reported_size == 119999 and e.inclusive_span == 120000
    assert e.mapped_reads == 12000 and e.average_coverage == 32
    assert e.copy_count == 8
    c, d, d2, s = g.breakpoint_edges
    assert isinstance(c, BreakpointEdge)
    assert c.reported_read_pairs == 0
    assert d.homology_size == 0 and d.homology_sequence == ""
    assert d.raw_fields[-1] == ""
    assert d2.homology_size == 3 and d2.homology_sequence == "ATG"
    assert s.start.external and s.start.position == -1 and not s.end.external
    assert s.reported_read_pairs == .0001
    assert s.homology_size is None and s.homology_sequence is None
    rows = edge_rows(g)
    assert rows[-1]["start_vertex"] == "chr11:-1-"
    assert rows[4]["raw_record"].endswith("\t")


def test_self_parallel_and_unknown_edges_are_preserved():
    e = "discordant\tchr11:199+->chr11:199+\t4\t2\t-2\tAC"
    g = parse_graph(f"{S}\n{SEQ}\n{B}\n{e}\n{e}\n"
                    "source\tchr11:-1-->chr11:100-\t1\t.0001\tNone\tNone")
    a,b,c = g.breakpoint_edges
    assert a.start == a.end
    assert a.raw_fields == b.raw_fields and a.line_no != b.line_no
    assert a.homology_size == -2
    assert c.start.token == "chr11:-1-"


@pytest.mark.parametrize("line", [
    "sequence\tchr11:100-\tchr11:199+\tNaN\t20\t99\t123",
    "sequence\tchr11:100-\tchr8:199+\t4\t20\t99\t123",
    "sequence\tchr11:199-\tchr11:100+\t4\t20\t99\t123",
    "sequence\tchr11:-1-\tchr11:199+\t4\t20\t99\t123",
    "sequence\tchr11:100+\tchr11:199-\t4\t20\t99\t123",
    "sequence\tchr11:100-\tchr11:199+\t4\t20\t99",
    "sequence\tchr11:100-\tchr11:199+\t4\t20\t99.5\t123",
])
def test_bad_sequence_record_fails(line):
    with pytest.raises(ValueError):
        parse_graph(f"{S}\n{line}\n{B}")


@pytest.mark.parametrize("line", [
    "discordant\tchr11:199+->chr11:100-\t4\t2\t0",  # missing final tab
    "discordant\tchr11:199+->chr11:100-\tinf\t2\t0\t",
    "discordant\tchr11:199+->chr11:100-\t4\tnan\t0\t",
    "discordant\tchr11:199->chr11:100-\t4\t2\t0\t",
    "discordant\tchr11:199+->chr11:-2-\t4\t2\t0\t",
    "discordant\tchr11:199+->chr11:100-\t4\t2\tbad\t",
    "other\tchr11:199+->chr11:100-\t4\t2\t0\t",
])
def test_bad_breakpoint_record_fails(line):
    with pytest.raises(ValueError):
        parse_graph(f"{S}\n{SEQ}\n{B}\n{line}")


@pytest.mark.parametrize("text", ["", S, B, f"{S}\n{B}\n{SEQ}",
                                  f"{S}\n{S}\n{B}"])
def test_missing_or_unexpected_sections_fail(text):
    with pytest.raises(ValueError):
        parse_graph(text)


def test_empty_graph_with_both_headers():
    assert not parse_graph(f"{S}\n{B}\n").edges
