import pytest

from genomeloom.amplicons import parse_cycles
from genomeloom.breakpoint_graph import parse_graph
from genomeloom.copy_number_flow import audit_copy_number_flow, allocation_status

H = "SequenceEdge: fields\n"
B = "BreakpointEdge: fields\n"
S = "Segment\t1\tchr1\t100\t199\n"
A = "chr1:100-"
Z = "chr1:199+"


def sequence(cn):
    return f"sequence\t{A}\t{Z}\t{cn}\t10\t99\t10\n"


def junction(a, b, cn, kind="discordant"):
    return f"{kind}\t{a}->{b}\t{cn}\t1\tNone\tNone\n"


def run(cycles, graph):
    return audit_copy_number_flow(parse_cycles(cycles), parse_graph(graph), "fixture")


def cyc(cn, tokens="1+", id=1):
    return f"Cycle={id};Copy_count={cn};Segments={tokens}\n"


@pytest.mark.parametrize("copy, expected", [(2, "Residual_capacity"), (5, "Matched_within_tolerance"), (7, "Overallocated")])
def test_capacity_status_and_vertex_balance(copy, expected):
    f, rows, vertices = run(S+cyc(copy), H+sequence(5)+B+junction(Z,A,5))
    assert {g["allocation_status"] for g in rows} == {expected}
    assert all(v["graph_balanced"] and v["demand_balanced"] for v in vertices)
    assert f["sequence_capacity_covered_ratio"] == min(copy,5)/5
    assert f["sequence_demand_to_graph_mass_ratio"] == copy/5


def test_repeated_traversal_and_multiple_paths():
    f, groups, _ = run(S+cyc(3,"1+,1+")+cyc(2,"1-",id=2),
                       H+sequence(8)+B+junction(Z,A,8))
    assert all(g["reported_path_demand"]==8 and g["n_path_traversals"]==3 for g in groups)
    assert f["n_sequence_traversals"]==3
    assert f["n_junction_traversals"]==3


def test_parallel_internal_and_source_groups():
    graph = (H+sequence(7)+B+junction(Z,A,2)+junction(A,Z,2)
             +junction("chr1:-1-", A,1,"source")+junction("chr2:-1-",A,2,"source")
             +junction("chr1:-1-",Z,3,"source"))
    f, groups, vertices = run(S+cyc(4)+cyc(3,"0+,1+,0-",id=2),graph)
    internal = next(g for g in groups if g["group_type"]=="internal")
    source = next(g for g in groups if g["group_type"]=="source" and g["vertex_a"]==A)
    assert internal["graph_CN"]==internal["reported_path_demand"]==4
    assert internal["n_candidate_edges"]==2
    assert source["graph_CN"]==source["reported_path_demand"]==3
    assert source["n_candidate_edges"]==2
    assert f["n_used_parallel_groups"]==2
    assert all(v["graph_balanced"] and v["demand_balanced"] for v in vertices)


def test_self_loop_twice():
    graph = H+sequence(6)+B+junction(Z,Z,3)+junction(A,A,3)
    f, _, vertices = run(S+cyc(3,"1+,1-"),graph)
    assert f["n_graph_unbalanced_self_once"]==2
    assert all(v["graph_balanced"] and v["demand_balanced"] for v in vertices)


def test_tiled_fragment_uses_every_sequence_edge_and_internal_junction():
    g = (H+"sequence\tchr1:100-\tchr1:149+\t6\t10\t49\t10\n"
         +"sequence\tchr1:150-\tchr1:199+\t6\t10\t49\t10\n"
         +B+junction("chr1:149+","chr1:150-",6,"concordant")+junction(Z,A,6))
    f, groups, vertices = run(S+cyc(3,"1-,1-"),g)
    assert f["n_sequence_traversals"]==f["n_junction_traversals"]==4
    assert all(r["reported_path_demand"]==6 for r in groups)
    assert all(r["demand_balanced"] for r in vertices)


def test_pathless_not_residual():
    f, groups, _ = run("Interval\t1\tchr1\t100\t199\n", H+sequence(5)+B+junction(Z,A,5))
    assert f["status"]=="No_reported_paths"
    assert f["sequence_capacity_covered_ratio"]==""
    assert {g["allocation_status"] for g in groups}=={"No_reported_paths"}


def test_missing_junction_blocks_entire_audit():
    with pytest.raises(ValueError,match="graph consistency"):
        run(S+cyc(3),H+sequence(5)+B)


def test_negative_capacity_flagged_without_sequence_coverage_ratio():
    f, groups, _ = run(S+cyc(3), H+sequence(-1)+B+junction(Z,A,-1))
    assert f["n_negative_capacity_groups"]==2
    assert all(g["has_negative_reported_CN"] for g in groups)
    assert f["sequence_capacity_covered_ratio"]==""


def test_tolerance_is_strict_vs_review():
    assert allocation_status(10.02,10)=="Overallocated"
    assert allocation_status(10.02,10,0.01,0.01)=="Matched_within_tolerance"
    assert allocation_status(10.2,10,0.01,0.01)=="Overallocated"
