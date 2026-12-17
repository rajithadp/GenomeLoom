"""Caller-reported AA copy-number allocation and vertex incidence checks.

The numerical flow audit uses the exact archive-tested bookkeeping and
fixed exploratory tolerances. It does not infer a new decomposition,
validate sequencing reads, or establish physical ecDNA localization.
"""
from __future__ import annotations

from collections import defaultdict
import math

from genomeloom.graph_consistency import GraphIndex, audit_path, vkey, pair, token

TIGHT_ABS = 1e-6
TIGHT_REL = 1e-6
REVIEW_ABS = 0.01
REVIEW_REL = 0.01


def require(ok, message):
    if not ok:
        raise ValueError(message)


def tol(a,b,abs_tol=TIGHT_ABS,rel_tol=TIGHT_REL):
    return max(abs_tol,rel_tol*max(abs(a),abs(b)))


def allocation_status(demand,capacity,abs_tol=TIGHT_ABS,rel_tol=TIGHT_REL):
    diff=demand-capacity
    threshold=tol(demand,capacity,abs_tol,rel_tol)
    if diff>threshold:
        return "Overallocated"
    if diff < -threshold:
        return "Residual_capacity"
    return "Matched_within_tolerance"


def group_edges(graph):
    """No parallel candidates are collapsed at the record level; pooling is
    explicitly an upper bound on capacity available for the same adjacency."""
    groups=defaultdict(list)
    for e in graph.edges:
        a,b=vkey(e.start.token),vkey(e.end.token)
        if e.kind=="sequence":
            key=("sequence",e.line_no)
        elif e.kind=="source":
            require(e.start.external != e.end.external,"Source edge lacks exactly one internal endpoint")
            key=("source",b if e.start.external else a)
        else:
            require(not (e.start.external or e.end.external),"Unexpected external breakpoint")
            key=("internal",pair(a,b))
        groups[key].append(e)
    return groups


def audit_copy_number_flow(cycles, graph, filename=""):
    """Return file summary, edge capacity groups, and internal vertex rows.

    All reported paths must be structurally consistent before allocation.
    Missing/ambiguous sequence mappings stop the audit rather than silently
    dropping a path. Parallel breakpoint edges are pooled, not assigned.
    Negative graph capacity is retained and flagged; it is not meaningful
    as a physical dosage. No biological classification is performed.
    """
    index=GraphIndex(graph)
    groups=group_edges(graph)
    by_line={e.line_no:k for k,edges in groups.items() for e in edges}
    require(len(by_line)==len(graph.edges),"Duplicate graph line number")
    demands=defaultdict(list)
    n_seq=n_junction=0
    for p in cycles.paths:
        summary,fragments,junctions=audit_path(index,filename,p)
        require(summary["graph_consistent"], f"Prior graph consistency not reproduced for {filename}:{p.id}")
        for f in fragments:
            lines=[int(s) for s in f["graph_sequence_lines"].split(";")]
            for line in lines:
                key=by_line[line]
                require(key[0]=="sequence","Sequence mapping did not resolve to sequence group")
                demands[key].append(p.copy_count)
                n_seq+=1
        for j in junctions:
            candidates=[int(s) for s in j["candidate_graph_lines"].split(";")]
            keys={by_line[line] for line in candidates}
            require(len(keys)==1,"Candidate junctions do not share an adjacency group")
            key=next(iter(keys))
            require(key[0]!="sequence","Junction mapped to sequence group")
            require(set(candidates)=={e.line_no for e in groups[key]},"Candidate group and prior matches differ")
            # One traversal consumes path CN once across the candidate group,
            # regardless of how many graph edges are parallel.
            demands[key].append(p.copy_count)
            n_junction+=1

    # Compare both graph capacity balance and reconstructed demand balance at
    # every internal graph vertex; an internal self-loop has two incidences.
    seq_cn=defaultdict(list)
    bp_cn=defaultdict(list)
    bp_cn_once=defaultdict(list)
    seq_demand=defaultdict(list)
    bp_demand=defaultdict(list)
    group_rows=[]
    for key,edges in groups.items():
        kind=key[0]
        capacity=math.fsum(e.copy_count for e in edges)
        demand=math.fsum(demands[key])
        a,b=vkey(edges[0].start.token),vkey(edges[0].end.token)
        if kind=="sequence":
            vertices=(a,b)
            for v in vertices:
                seq_cn[v].append(capacity)
                seq_demand[v].append(demand)
            length=edges[0].inclusive_span
        elif kind=="source":
            vertices=(key[1],)
            length=0
        else:
            vertices=key[1]
            length=0
        if kind!="sequence":
            for v in vertices:
                bp_cn[v].append(capacity)
                bp_demand[v].append(demand)
            for v in set(vertices):
                bp_cn_once[v].append(capacity)
        group_rows.append(dict(file=filename,group_type=kind,
                               vertex_a=token(vertices[0]),
                               vertex_b=token(vertices[1]) if len(vertices)==2 else "External/unknown",
                               graph_lines=";".join(str(e.line_no) for e in edges),
                               graph_edge_types=";".join(e.kind for e in edges),
                               n_candidate_edges=len(edges),
                               graph_CN=capacity,
                               reported_path_demand=demand,
                               residual_CN=capacity-demand,
                               overallocated_CN=max(0.0,demand-capacity),
                               n_path_traversals=len(demands[key]),
                               sequence_inclusive_bp=length,
                               has_negative_reported_CN=any(e.copy_count<0 for e in edges),
                               allocation_status=allocation_status(demand,capacity) if cycles.paths else "No_reported_paths",
                               review_status=allocation_status(demand,capacity,REVIEW_ABS,REVIEW_REL)
                                             if cycles.paths else "No_reported_paths"))

    require(set(bp_cn).issubset(seq_cn),"Unmatched internal breakpoint vertex")
    vertex_rows=[]
    for v in sorted(seq_cn):
        a,b,b_once=math.fsum(seq_cn[v]),math.fsum(bp_cn[v]),math.fsum(bp_cn_once[v])
        da,db=math.fsum(seq_demand[v]),math.fsum(bp_demand[v])
        vertex_rows.append(dict(file=filename,vertex=token(v),
                                sequence_CN=a,breakpoint_incidence_CN=b,
                                breakpoint_self_counted_once_CN=b_once,
                                graph_balance_difference=a-b,
                                graph_balance_once_difference=a-b_once,
                                graph_balanced=abs(a-b)<=tol(a,b),
                                graph_balanced_review=abs(a-b)<=tol(a,b,REVIEW_ABS,REVIEW_REL),
                                graph_balanced_self_once=abs(a-b_once)<=tol(a,b_once),
                                sequence_path_demand=da,breakpoint_path_demand=db,
                                demand_balance_difference=da-db,
                                demand_balanced=abs(da-db)<=tol(da,db)))
    seq=[r for r in group_rows if r["group_type"]=="sequence"]
    cap_mass=math.fsum(r["graph_CN"]*r["sequence_inclusive_bp"] for r in seq)
    demand_mass=math.fsum(r["reported_path_demand"]*r["sequence_inclusive_bp"] for r in seq)
    nonnegative=not any(r["has_negative_reported_CN"] for r in seq)
    covered_mass=math.fsum(min(r["graph_CN"],r["reported_path_demand"])*r["sequence_inclusive_bp"] for r in seq)
    fraction=lambda numerator: numerator/cap_mass if cap_mass>0 and nonnegative and cycles.paths else ""
    file_row=dict(file=filename,n_paths=len(cycles.paths),
                  n_graph_edges=len(graph.edges),n_capacity_groups=len(group_rows),
                  n_parallel_groups=sum(r["n_candidate_edges"]>1 for r in group_rows),
                  n_used_parallel_groups=sum(r["n_candidate_edges"]>1 and r["n_path_traversals"]>0 for r in group_rows),
                  n_sequence_traversals=n_seq,n_junction_traversals=n_junction,
                  n_overallocated_tight=sum(r["allocation_status"]=="Overallocated" for r in group_rows),
                  n_overallocated_review=sum(r["review_status"]=="Overallocated" for r in group_rows),
                  n_residual_groups=sum(r["allocation_status"]=="Residual_capacity" for r in group_rows),
                  max_overallocated_CN=max((r["overallocated_CN"] for r in group_rows),default=0),
                  n_negative_capacity_groups=sum(r["has_negative_reported_CN"] for r in group_rows),
                  n_vertices=len(vertex_rows),
                  n_graph_unbalanced_tight=sum(not r["graph_balanced"] for r in vertex_rows),
                  n_graph_unbalanced_review=sum(not r["graph_balanced_review"] for r in vertex_rows),
                  n_graph_unbalanced_self_once=sum(not r["graph_balanced_self_once"] for r in vertex_rows),
                  n_path_demand_unbalanced=sum(not r["demand_balanced"] for r in vertex_rows),
                  sequence_graph_CN_bp=cap_mass,sequence_path_CN_bp=demand_mass,
                  sequence_demand_to_graph_mass_ratio=fraction(demand_mass),
                  sequence_capacity_covered_ratio=fraction(covered_mass),
                  status="Audited" if cycles.paths else "No_reported_paths")
    return file_row,group_rows,vertex_rows
