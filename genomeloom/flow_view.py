"""Streamlit presentation of the AA copy-number bookkeeping audit."""
from __future__ import annotations

import pandas as pd
import streamlit as st

from genomeloom.copy_number_flow import (
    TIGHT_ABS, TIGHT_REL, REVIEW_ABS, REVIEW_REL, audit_copy_number_flow,
)


@st.cache_data(show_spinner=False)
def _flow(cycles, graph, filename):
    return audit_copy_number_flow(cycles, graph, filename)


def _download(label, frame, name, key, cycles_name, graph_name, assembly):
    export = frame.assign(cycles_file=cycles_name, graph_file=graph_name,
                          reference_assembly=assembly,
                          tight_abs_CN=TIGHT_ABS, tight_rel_fraction=TIGHT_REL,
                          review_abs_CN=REVIEW_ABS, review_rel_fraction=REVIEW_REL,
                          check_scope="Reported AA capacity and reconstructed path demand only")
    st.download_button(label, export.to_csv(index=False, sep="\t"), name,
                       mime="text/tab-separated-values", key=key)


def show_flow_results(cycles, graph, cycles_name, graph_name, assembly):
    if not graph.sequence_edges:
        st.warning("No sequence edges reported; a copy-number flow audit is not possible.")
        return
    try:
        summary, groups, vertices = _flow(cycles, graph, cycles_name)
    except (ValueError, OverflowError) as exc:
        st.warning(f"Copy-number flow not assessed: {exc}. "
                   "Inspect Graph-to-path consistency and confirm input pairing.")
        return

    group_df = pd.DataFrame(groups)
    vertex_df = pd.DataFrame(vertices)
    st.caption("Demand = path copy count × number of traversals, summed over all paths. "
               "Parallel breakpoint capacities are pooled by matching oriented endpoints "
               "(source edges by internal vertex); no individual assignment is inferred.")
    st.caption("Strict tolerance: max(0.000001 CN, 0.0001% of the larger absolute quantity). "
               "Review tolerance: max(0.01 CN, 1% of the larger absolute quantity). "
               "These are numerical conventions, not biological significance thresholds.")

    has_paths = bool(summary["n_paths"])
    negative = bool(summary["n_negative_capacity_groups"])
    if not has_paths:
        st.info("No reconstructed paths reported. Graph capacity balance can be inspected, "
                "but no path allocation or absence of ecDNA is inferred.")
    if negative:
        st.warning("Negative caller-reported copy counts detected. Allocation arithmetic is "
                   "retained for diagnosis only; do not interpret it as nonnegative physical capacity.")
    if has_paths and not negative and summary["n_overallocated_review"]:
        st.warning(f'{summary["n_overallocated_review"]:,} capacity groups exceed the review '
                   "tolerance. Check caller decomposition and input pairing; flags do not prove "
                   "a biological inconsistency.")
    elif has_paths and not negative and summary["n_overallocated_tight"]:
        st.info("Some capacity groups exceed the strict tolerance but not the review tolerance.")
    elif has_paths and not negative:
        st.success("No capacity groups exceed the strict allocation tolerance.")

    a, b, c, d = st.columns(4)
    a.metric("Reported paths", f'{summary["n_paths"]:,}')
    b.metric("Capacity groups", f'{summary["n_capacity_groups"]:,}')
    c.metric("Over-allocated (review)", f'{summary["n_overallocated_review"]:,}' if has_paths and not negative else "N/A")
    coverage = summary["sequence_capacity_covered_ratio"]
    d.metric("Sequence capacity covered", f"{coverage:.2%}" if coverage != "" and not negative else "N/A")
    st.caption("Coverage is the inclusive-span-weighted sum of min(path demand, graph CN) "
               "divided by the span-weighted sequence graph CN. It is not a fraction of cells, "
               "reads, or molecules. Residual graph capacity does not imply failure.")

    st.markdown("**Capacity allocation**")
    statuses = ["Overallocated", "Matched_within_tolerance", "Residual_capacity", "No_reported_paths"]
    allocation = (group_df.groupby(["group_type", "allocation_status"]).size()
                  .unstack(fill_value=0).reindex(columns=statuses, fill_value=0))
    allocation = allocation.reset_index()
    allocation["Overallocated_review"] = [
        int(((group_df["group_type"] == k) & (group_df["review_status"] == "Overallocated")).sum())
        for k in allocation["group_type"]]
    st.dataframe(allocation, hide_index=True)
    st.caption(f'{summary["n_parallel_groups"]:,} pooled parallel groups; '
               f'{summary["n_used_parallel_groups"]:,} traversed by reported paths.')

    st.markdown("**Capacity group details**")
    options = ["All groups", "Over-allocated (strict)", "Over-allocated (review)",
               "Residual capacity (strict)", "Matched (strict)", "Parallel groups",
               "Negative capacity", "No reported paths"]
    default = "Over-allocated (strict)" if summary["n_overallocated_tight"] else "All groups"
    mode = st.selectbox("Filter capacity groups", options, index=options.index(default),
                        key="flow_group_filter")
    predicates = {
        "Over-allocated (strict)": group_df["allocation_status"] == "Overallocated",
        "Over-allocated (review)": group_df["review_status"] == "Overallocated",
        "Residual capacity (strict)": group_df["allocation_status"] == "Residual_capacity",
        "Matched (strict)": group_df["allocation_status"] == "Matched_within_tolerance",
        "Parallel groups": group_df["n_candidate_edges"] > 1,
        "Negative capacity": group_df["has_negative_reported_CN"],
        "No reported paths": group_df["allocation_status"] == "No_reported_paths",
    }
    selected = group_df if mode == "All groups" else group_df[predicates[mode]]
    selected = selected.sort_values("overallocated_CN", ascending=False, kind="stable")
    st.dataframe(selected.drop(columns=["file"]), hide_index=True)
    if selected.empty:
        st.caption("No capacity groups match the selected filter.")
    _download("Download all capacity groups (TSV)", group_df, "copy_number_capacity_groups.tsv",
              "flow_groups_download", cycles_name, graph_name, assembly)
    st.markdown("**Vertex incidence balance**")
    n = summary["n_vertices"]
    b_rows = [
        {"Check": "Graph capacity — strict", "Balanced": n-summary["n_graph_unbalanced_tight"], "Vertices": n},
        {"Check": "Graph capacity — review", "Balanced": n-summary["n_graph_unbalanced_review"], "Vertices": n},
    ]
    if has_paths:
        b_rows.append({"Check": "Path demand — strict", "Balanced": n-summary["n_path_demand_unbalanced"], "Vertices": n})
    st.dataframe(pd.DataFrame(b_rows), hide_index=True)
    if summary["n_graph_unbalanced_review"]:
        st.warning("Some graph vertices exceed the review balance tolerance.")
    if has_paths and summary["n_path_demand_unbalanced"]:
        st.warning("Reconstructed demand is not balanced at all internal vertices. Review the audit before interpreting allocation.")
    st.caption("Sequence CN is compared to incident breakpoint CN at each internal oriented vertex. "
               "A self-loop contributes two incidences. Demand balance checks bookkeeping rather than capacity feasibility.")
    modes_v = ["All vertices", "Graph imbalance (strict)", "Graph imbalance (review)"]
    if has_paths:
        modes_v.append("Path demand imbalance (strict)")
    mode_v = st.selectbox("Filter vertex balances", modes_v, key="flow_vertex_filter")
    pred_v = {"Graph imbalance (strict)": ~vertex_df["graph_balanced"],
              "Graph imbalance (review)": ~vertex_df["graph_balanced_review"],
              "Path demand imbalance (strict)": ~vertex_df["demand_balanced"]}
    vv = vertex_df if mode_v == "All vertices" else vertex_df[pred_v[mode_v]]
    st.dataframe(vv.drop(columns=["file"]), hide_index=True)
    if vv.empty:
        st.caption("No vertices match the selected filter.")
    _download("Download all vertex balances (TSV)", vertex_df, "copy_number_vertex_balances.tsv",
              "flow_vertices_download", cycles_name, graph_name, assembly)
    _download("Download file flow summary (TSV)", pd.DataFrame([summary]), "copy_number_flow_summary.tsv",
              "flow_summary_download", cycles_name, graph_name, assembly)
