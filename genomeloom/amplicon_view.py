"""Optional Streamlit view of imported amplicon structures."""
from __future__ import annotations

from html import escape
from pathlib import Path

import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from genomeloom.amplicons import DEMO_CYCLES, ReconstructedPath, fragment_rows, parse_cycles


_COLORS = ("#2B7A78", "#B95D7B", "#497EB0", "#8A6CB0", "#BF8540", "#529A72",
           "#718096", "#CA6553", "#5D6A9E", "#997B51")
_MAX_BYTES = 20 * 1024 * 1024


def make_path_figure(path: ReconstructedPath) -> go.Figure:
    """Show reported order, orientation and proportional fragment lengths."""
    chromosomes = sorted({f.segment.chrom for f in path.fragments})
    palette = {c: _COLORS[i % len(_COLORS)] for i, c in enumerate(chromosomes)}
    fig = go.Figure()
    offset = 0
    seen: set[str] = set()
    for i, f in enumerate(path.fragments, 1):
        s = f.segment
        label = f"{i}: S{s.id}{f.orientation}"
        hover = (f"Fragment {i} · S{s.id}{f.orientation}<br>"
                 f"{escape(s.chrom)}:{s.start:,}–{s.end:,}<br>"
                 f"Length: {s.length_bp:,} bp<extra></extra>")
        name = escape(s.chrom)
        common = dict(name=name, legendgroup=name, showlegend=name not in seen,
                      marker_color=palette[s.chrom], hovertemplate=hover)
        if path.circular:
            width = 360 * s.length_bp / path.length_bp
            theta = 360 * (offset + s.length_bp / 2) / path.length_bp
            fig.add_trace(go.Barpolar(r=[0.35], base=[0.65], theta=[theta],
                                      width=[width * 0.97], **common))
            # Text as a separate trace: marker positions are the path's ordering.
            if width >= 15:
                fig.add_trace(go.Scatterpolar(r=[1.11], theta=[theta], text=[label],
                                              mode="text", showlegend=False,
                                              hoverinfo="skip", textfont_size=12))
        else:
            fig.add_trace(go.Bar(x=[s.length_bp], base=[offset], y=["Path"],
                                 orientation="h", text=[label], textposition="auto",
                                 **common))
        seen.add(name)
        offset += s.length_bp
    fig.update_layout(
        height=470 if path.circular else 310,
        margin=dict(l=25, r=25, t=30, b=35),
        legend_title_text="Source chromosome",
        legend=dict(orientation="h", y=-0.10),
    )
    if path.circular:
        fig.update_layout(polar=dict(radialaxis=dict(visible=False, range=[0, 1.28]),
                                     angularaxis=dict(visible=False, direction="clockwise",
                                                      rotation=90)),
                          annotations=[dict(text=f"{path.length_bp:,} bp<br>reported cycle",
                                            x=0.5, y=0.5, xref="paper", yref="paper",
                                            showarrow=False)])
    else:
        fig.update_layout(barmode="overlay", xaxis_title="Position along reported path (bp)",
                          yaxis=dict(showticklabels=False), xaxis=dict(range=[0, path.length_bp]))
    return fig


def _read_local(path: str) -> str:
    with Path(path).expanduser().open("rb") as handle:
        raw = handle.read(_MAX_BYTES + 1)
    if len(raw) > _MAX_BYTES:
        raise ValueError("Cycles file exceeds the 20 MiB explorer limit.")
    return raw.decode("utf-8-sig")


@st.cache_data(show_spinner=False)
def _parse(text: str, source: str, assembly: str):
    return parse_cycles(text, source=source, assembly=assembly)


def show_amplicon_explorer() -> None:
    st.title("Amplicon Explorer")
    st.caption("Inspect externally reconstructed amplification paths and breakpoint graphs.")
    st.warning("Imported computational paths do not establish physical ecDNA localisation. "
               "This explorer does not call ecDNA; read-evidence inspection does not independently realign reads.")
    from genomeloom.project_view import show_project_loader
    project = show_project_loader()
    view = st.radio("Inspect", ["Reconstructed paths", "Dashboard", "Breakpoint graph", "Graph-to-path consistency", "Copy-number flow", "Path annotations", "Breakpoint read evidence", "Integrated report", "Classifier features", "Integrated visualisation", "Architecture comparison", "Cross-caller amplicon matching", "Native reconstructions"],
                    horizontal=True, key="amplicon_view_mode")
    if view == "Cross-caller amplicon matching":
        from genomeloom.amplicon_matching_view import show_amplicon_matching
        if project:
            st.caption("This view compares independent graph folders; the loaded project's single-path selection is not used.")
        show_amplicon_matching()
        return
    if view == "Native reconstructions":
        from genomeloom.native_workspace_view import show_native_workspace
        if project:
            st.caption("Native reconstruction inputs are independent of the loaded single-path project.")
        show_native_workspace()
        return
    selected_path_id = None
    if project:
        from genomeloom.consistency_view import _load_pair
        from genomeloom.dashboard_view import select_project_path
        cycles, graph = _load_pair(project["cycles_text"], project["graph_text"], project["assembly"])
        selected_path_id = select_project_path(project, cycles)
    if view == "Architecture comparison":
        from genomeloom.architecture_view import show_architecture_comparison
        show_architecture_comparison(project=project,selected_path_id=selected_path_id)
        return
    if view == "Dashboard":
        from genomeloom.dashboard_view import show_dashboard
        if project:
            show_dashboard(cycles, graph, project["cycles_name"], project, selected_path_id)
        else:
            from genomeloom.consistency_view import DEMO_PAIRED_CYCLES, DEMO_PAIRED_GRAPH, _load_pair
            st.info("Invented dashboard demonstration. Load a project folder above to explore your own inputs.")
            cycles, graph = _load_pair(DEMO_PAIRED_CYCLES, DEMO_PAIRED_GRAPH, "Synthetic")
            demo_path = st.selectbox("Demonstration path", [p.id for p in cycles.paths], key="dashboard_demo_path")
            show_dashboard(cycles, graph, "synthetic_cycles.txt", None, demo_path)
        return
    if view == "Breakpoint read evidence":
        if project:
            st.caption("Standalone breakpoint scan: endpoints and BAM are declared separately from the project path.")
        from genomeloom.evidence_view import show_evidence_explorer
        show_evidence_explorer()
        return
    if view == "Breakpoint graph":
        if project:
            st.caption("Full reported amplicon graph (all paths).")
        from genomeloom.graph_view import show_graph_explorer
        show_graph_explorer(project=project)
        return
    if view in ("Graph-to-path consistency", "Copy-number flow", "Integrated report", "Classifier features", "Integrated visualisation"):
        if project and view == "Copy-number flow":
            st.caption("Allocation across all reported paths; the shared path selection does not restrict this audit.")
        from genomeloom.consistency_view import show_consistency_explorer
        show_consistency_explorer(flow_only=(view == "Copy-number flow"), report_only=(view == "Integrated report"),
                                  feature_only=(view == "Classifier features"), project=project,
                                  selected_path_id=selected_path_id, visual_only=(view == "Integrated visualisation"))
        return
    if project:
        text, filename, source, assembly = (project["cycles_text"], project["cycles_name"],
                                            "AmpliconArchitect", project["assembly"])
    else:
        mode = st.radio("Cycles data", ["Synthetic demonstration", "Upload cycles file", "Local cycles file"],
                        horizontal=True, key="amplicon_source_mode")
        if mode == "Synthetic demonstration":
            text, filename, source, assembly = DEMO_CYCLES, "synthetic.cycles.txt", "Synthetic", "Synthetic"
            st.info("Invented fragments and copy counts for software testing, not biological evidence.")
        else:
            source = st.selectbox("Caller", ["CoRAL", "AmpliconArchitect", "Other compatible caller"],
                                  key="amplicon_caller")
            assembly = st.selectbox("Source reference assembly", ["Unspecified", "GRCh38", "GRCh37", "Other"],
                                    key="amplicon_assembly")
            try:
                if mode == "Upload cycles file":
                    uploaded = st.file_uploader("Cycles text file", type=["txt", "cycles"],
                                                key="amplicon_upload")
                    if uploaded is None:
                        return
                    raw = uploaded.getvalue()
                    if len(raw) > _MAX_BYTES:
                        raise ValueError("Cycles file exceeds the 20 MiB explorer limit.")
                    text, filename = raw.decode("utf-8-sig"), uploaded.name
                else:
                    local = st.text_input("Path to cycles text file", key="amplicon_local_path")
                    if not local.strip():
                        return
                    text, filename = _read_local(local), Path(local).name
            except (OSError, UnicodeError, ValueError) as exc:
                st.error(f"Cannot read cycles file: {exc}")
                return

    try:
        imported = _parse(text, source, assembly)
    except ValueError as exc:
        st.error(f"Invalid cycles file: {exc}")
        return
    st.caption(f"Source: {filename} · Caller: {source} · Reference: {assembly}")
    if not imported.paths:
        st.info(f"No reconstructed paths reported ({len(imported.intervals)} source intervals). "
                "This does not establish absence of ecDNA or a completed reconstruction.")
        return
    summary = pd.DataFrame([
        {"Path": p.id, "Topology": p.topology, "Reported copy count": p.copy_count,
         "Length (bp)": p.length_bp, "Fragment occurrences": len(p.fragments)}
        for p in imported.paths
    ])
    st.dataframe(summary, hide_index=True)
    by_id = {p.id: p for p in imported.paths}
    choice = selected_path_id if project else st.selectbox("Path to inspect", list(by_id),
                          format_func=lambda i: f"Path {i} — {by_id[i].topology}",
                          key="amplicon_path_id")
    path = by_id[choice]
    if path.linear_path_rotated:
        st.info("Legacy linear path: rotated the source token list at 0+ to preserve "
                "the continuous fragment order from source to sink. No orientations were reversed.")
        st.caption("Original segment tokens: " + ", ".join(path.source_tokens))
    if view == "Path annotations":
        from genomeloom.annotation_view import show_annotation_explorer
        show_annotation_explorer(path, assembly, filename, source, project=project)
        return
    st.plotly_chart(make_path_figure(path), use_container_width=True, key="amplicon_topology")
    rows = pd.DataFrame(fragment_rows(path))
    st.dataframe(rows, hide_index=True)
    export = rows.assign(caller=source, assembly=assembly, source_file=filename,
                         coordinate_note="Source first/last coordinates; no conversion",
                         reported_segment_tokens=",".join(path.source_tokens),
                         linear_path_rotated=path.linear_path_rotated)
    st.download_button("Download ordered fragment table (TSV)", export.to_csv(index=False, sep="\t"),
                       f"amplicon_path_{path.id}.tsv", mime="text/tab-separated-values",
                       key="amplicon_download")
    st.caption("Fragment lengths use inclusive first/last coordinates. Repeated segments count "
               "toward the total path length. Copy count is the caller's path-level estimate, "
               "not a per-segment or cellular ecDNA count.")
    if path.metadata or imported.path_constraints:
        with st.expander("Imported caller metadata (unvalidated)"):
            st.json(dict(path.metadata))
            if imported.path_constraints:
                st.text("\n".join(imported.path_constraints))
