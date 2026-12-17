"""Read-only dashboard summaries using the established GenomeLoom audits.

Keep amplicon-level, all-path allocation and selected-path information separate.
No optional BAM/annotation/feature scan is started here.
"""
from __future__ import annotations

from genomeloom.graph_consistency import GraphIndex, audit_path
from genomeloom.copy_number_flow import audit_copy_number_flow
from genomeloom.classifier_profiles import match_profile_file
from genomeloom.project_inputs import check_project_profile


def summarize_amplicon(cycles, graph, cycles_name):
    """Retain the original path summaries and flow summary without reinterpreting them."""
    index = GraphIndex(graph)
    rows = [audit_path(index, cycles_name, path)[0] for path in cycles.paths]
    flow, error = None, None
    try:
        if not graph.sequence_edges:
            raise ValueError("No reported sequence edges.")
        flow, _, _ = audit_copy_number_flow(cycles, graph, cycles_name)
    except (ValueError, OverflowError) as exc:
        error = str(exc)
    return dict(n_paths=len(rows), n_cyclic=sum(p.circular for p in cycles.paths),
                n_linear=sum(not p.circular for p in cycles.paths),
                n_graph_edges=len(graph.edges),
                n_graph_consistent=sum(r["graph_consistent"] for r in rows) if rows else None,
                path_summaries=rows, flow_summary=flow, flow_error=error)


def allocation_display_values(summary):
    """Unavailable or negative-capacity allocation must not look like a zero result."""
    flow = summary["flow_summary"]
    if flow is None or not flow["n_paths"] or flow["n_negative_capacity_groups"]:
        return dict(overallocated_review=None, sequence_capacity_covered_ratio=None)
    ratio = flow["sequence_capacity_covered_ratio"]
    return dict(overallocated_review=flow["n_overallocated_review"],
                sequence_capacity_covered_ratio=ratio if ratio != "" else None)


def project_profile_overview(project):
    """Match the confirmed project profile and check its raw digest again.

    Returns an explicit unavailable status for missing/changed inputs;
    never labels a selected path as ecDNA or treats missing flags as negative.
    """
    if not project or not project.get("profile_path"):
        return dict(status="Not_requested", reported_row=None, warnings=[], error=None)
    try:
        profile = check_project_profile(project)
        result = match_profile_file(profile, sample=project["sample"],
                                    amplicon_number=project["amplicon"],
                                    assembly=project["assembly"],
                                    classifier_version=project["classifier_version"])
        if result["raw_file_sha256"] != project["profile_sha256"]:
            raise ValueError("Selected classifier profile changed; clear project and rescan.")
        return result
    except (OSError, UnicodeError, ValueError) as exc:
        return dict(status="Not_assessed", reported_row=None, warnings=[], error=str(exc))
