"""Unified project overview and path selection for the Amplicon Explorer."""
from __future__ import annotations

import pandas as pd
import streamlit as st

from genomeloom.amplicons import fragment_rows
from genomeloom.dashboard_data import (
    summarize_amplicon, allocation_display_values, project_profile_overview,
)

_SELECTION = "project_path_selection"
_WIDGET = "project_path_id"
_PATH_SNAPSHOTS = ("integrated_amplicon_snapshot", "path_junction_scan_result", "path_profile_result")


def select_project_path(project, cycles):
    """A stable path selector, rendered above the navigation on every loaded-project view."""
    paths = {p.id:p for p in cycles.paths}
    if not paths:
        st.caption("No reported path available for selection.")
        st.session_state.pop(_SELECTION, None)
        st.session_state.pop(_WIDGET, None)
        return None
    previous = st.session_state.get(_SELECTION, {})
    last = previous.get("path_id") if previous.get("project_id") == project["id"] else None
    if last not in paths:
        last = next(iter(paths))
        st.session_state.pop(_WIDGET, None)
    if st.session_state.get(_WIDGET, last) not in paths:
        st.session_state.pop(_WIDGET, None)
    # Keep widget parameters stable across reruns. Restore the durable selection
    # only if Streamlit removed its widget state while another workspace showed.
    if _WIDGET not in st.session_state and last != next(iter(paths)):
        st.session_state[_WIDGET] = last
    picked = st.selectbox("Project path", list(paths),
                          format_func=lambda i: (
                              f"Path {i} · {'Cyclic' if paths[i].circular else 'Linear'} · "
                              f"{paths[i].length_bp:,} bp · CN {paths[i].copy_count:g}"),
                          key=_WIDGET)
    selection = dict(project_id=project["id"], path_id=picked)
    if previous != selection:
        for key in _PATH_SNAPSHOTS:
            st.session_state.pop(key, None)
    st.session_state[_SELECTION] = selection
    return picked


@st.cache_data(show_spinner=False)
def _overview(cycles, graph, cycles_name):
    return summarize_amplicon(cycles, graph, cycles_name)


def _metric_value(value):
    return "Not assessed" if value is None else f"{value:,}"


def show_dashboard(cycles, graph, cycles_name, project, path_id):
    """Give a compact overview without running optional evidence scans."""
    from genomeloom.amplicon_view import make_path_figure
    from genomeloom.topology_style import topology_plot_config

    with st.spinner("Summarizing reported paths and graph…"):
        summary = _overview(cycles, graph, cycles_name)
    flow = allocation_display_values(summary)
    st.subheader("Amplicon overview")
    n = summary["n_paths"]
    consistent = summary["n_graph_consistent"]
    a,b,c,d = st.columns(4)
    a.metric("Reported paths", n)
    b.metric("Graph-consistent paths", f"{consistent}/{n}" if consistent is not None else "Not assessed")
    c.metric("Graph edges", summary["n_graph_edges"])
    d.metric("Over-allocated groups (review)", _metric_value(flow["overallocated_review"]))
    st.caption(f'{summary["n_cyclic"]} reported cyclic · {summary["n_linear"]} reported linear. '
               "Graph checks test coordinate tiling and edge existence; allocation covers all reported paths.")
    if consistent is not None and consistent != n:
        st.warning("Some reported paths have structural discrepancies. Review Graph-to-path consistency.")
    if not n:
        st.info("No reported paths. This does not establish ecDNA absence.")
    with st.expander("Copy-number flow overview"):
        if summary["flow_error"]:
            st.warning("Flow not assessed: " + summary["flow_error"])
        elif summary["flow_summary"]["n_negative_capacity_groups"]:
            st.warning("Negative caller-reported capacity; allocation display is not assessed.")
        elif summary["flow_summary"]["n_paths"] and flow["overallocated_review"]:
            st.warning("Reported demand exceeds graph capacity in some pooled groups at the numerical review tolerance.")
        ratio = flow["sequence_capacity_covered_ratio"]
        x,y = st.columns(2)
        x.metric("Sequence capacity covered", f"{ratio:.2%}" if ratio is not None else "Not assessed")
        y.metric("Capacity groups", _metric_value(summary["flow_summary"]["n_capacity_groups"]
                                                  if summary["flow_summary"] else None))
        st.caption("Inclusive-span-weighted sequence capacity coverage. Not a fraction of cells or molecules. "
                   "Open Copy-number flow for numerical tolerances and complete diagnostics.")

    if project:
        profile = project_profile_overview(project)
        st.markdown("**External classifier — amplicon level**")
        if profile["status"] == "Matched":
            row = profile["reported_row"]
            for col, field, label in zip(st.columns(4),
                     ("amplicon_decomposition_class","ecDNA+","BFB+","FAN+"),
                     ("Decomposition class","ecDNA+","BFB+","FAN+")):
                col.metric(label, str(row.get(field) or "Not reported"))
            st.caption("Reported external predictions; not labels for the selected path or proof of physical ecDNA.")
            with st.expander("Classifier profile details"):
                st.dataframe(pd.DataFrame([{"Field":k,"Reported value":v} for k,v in row.items()]),
                             hide_index=True)
                st.caption(f'Profile SHA-256: {profile["raw_file_sha256"]}')
                if project["classifier_version"]:
                    st.caption("Declared classifier version: " + project["classifier_version"])
                for warning in profile["warnings"]:
                    st.warning(warning)
        elif profile["status"] == "Not_requested":
            st.caption("No classifier profile selected. Classification not assessed.")
        else:
            st.warning("Classifier profile unavailable: " + (profile["error"] or profile["status"]))

    if not cycles.paths:
        return
    path = next(p for p in cycles.paths if p.id == path_id)
    row = next(r for r in summary["path_summaries"] if r["path_id"] == path_id)
    st.subheader(f"Path {path.id} — {path.topology.removeprefix('Reported ')}")
    a,b,c = st.columns(3)
    a.metric("Reported path length", f"{path.length_bp:,} bp")
    b.metric("Fragment occurrences", len(path.fragments))
    c.metric("Reported path copy count", f"{path.copy_count:g}")
    plot, details = st.columns([3,2])
    with plot:
        fig = make_path_figure(path)
        # Reuse the validated diagram geometry, reducing height for the overview only.
        fig.update_layout(height=390 if path.circular else 280)
        st.plotly_chart(fig,use_container_width=True,config=topology_plot_config(),key="dashboard_topology")
    with details:
        st.markdown("**Selected-path checks**")
        st.caption("Source chromosomes: " + ", ".join(sorted({f.segment.chrom for f in path.fragments})))
        st.metric("Mapped fragment occurrences",
                  f'{row["exact_fragments"] + row["tiled_fragments"]}/{row["n_fragments"]}')
        st.metric("Present junction checks", f'{row["present_junctions"]}/{row["n_junction_checks"]}')
        if row["graph_consistent"]:
            st.success("All tested mappings and junctions present.")
        else:
            st.warning("Structural discrepancies require review.")
        st.caption("These are graph checks, not independent sequencing support.")
    with st.expander("Reported path inventory"):
        frame = pd.DataFrame(summary["path_summaries"])
        st.dataframe(frame[["path_id","topology","length_bp","path_copy_count","n_fragments",
                            "graph_consistent"]], hide_index=True)
    with st.expander("Selected path fragments"):
        st.dataframe(pd.DataFrame(fragment_rows(path)),hide_index=True)
        if path.linear_path_rotated:
            st.caption("Legacy linear path normalized at 0+ without reversing orientations.")
            st.text("Original segment tokens: " + ", ".join(path.source_tokens))
    st.caption("Use the sidebar analysis sections for detailed tables, optional annotations, classifier features, "
               "BAM evidence and report exports. Changing the project path updates all path-based panels.")
