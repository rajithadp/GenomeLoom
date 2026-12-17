"""Standalone AA graph inspection. Layout is schematic, not genomic scale."""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import replace
from html import escape
from pathlib import Path
import math

import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from genomeloom.breakpoint_graph import (
    DEMO_GRAPH, EDGE_TYPES, GraphEdge, edge_rows, parse_graph,
)

_COLORS = {"sequence": "#287D78", "concordant": "#89929C",
           "discordant": "#B65D7C", "source": "#7868AD"}
_LIMIT = 20 * 1024 * 1024
_PLOT_LIMIT = 150


def make_graph_figure(edges: tuple[GraphEdge, ...]) -> go.Figure:
    """Draw reported vertex pairs in lanes, retaining loops and parallel edges."""
    fig = go.Figure()
    by_lane = defaultdict(set)
    for edge in edges:
        for v in (edge.start, edge.end):
            by_lane[(v.external, "" if v.external else v.chrom)].add(v)
    lanes = sorted(by_lane)
    positions = {}
    labels = []
    for row, lane in enumerate(lanes):
        vertices = sorted(by_lane[lane], key=lambda v: (v.chrom, v.position, v.side, v.token))
        for i, v in enumerate(vertices):
            positions[v] = ((i + 1) / (len(vertices) + 1), -row)
        labels.append("External / unknown" if lane[0] else lane[1])
    grouped = {kind: ([], [], [], [], []) for kind in EDGE_TYPES}
    parallel = Counter()
    for edge in edges:
        a, b = positions[edge.start], positions[edge.end]
        pair = tuple(sorted((edge.start.token, edge.end.token)))
        occurrence = parallel[pair]
        parallel[pair] += 1
        if a == b:
            r = 0.012 + occurrence * 0.004
            pts = [(a[0] + r * math.sin(t * math.pi / 12),
                    a[1] + r * 9 * (1 - math.cos(t * math.pi / 12)))
                   for t in range(25)]
        else:
            bend = (0.25 + 0.07 * occurrence) if a[1] == b[1] else 0.06 * occurrence
            pts = [((1-t)*a[0]+t*b[0], (1-t)*a[1]+t*b[1]+4*bend*t*(1-t))
                   for t in (i / 12 for i in range(13))]
        xs, ys, mx, my, hover = grouped[edge.kind]
        xs.extend([p[0] for p in pts] + [None])
        ys.extend([p[1] for p in pts] + [None])
        x, y = pts[len(pts)//2]
        mx.append(x)
        my.append(y)
        hover.append(f"{escape(edge.kind)} · line {edge.line_no}<br>"
                     f"{escape(edge.start.token)} ↔ {escape(edge.end.token)}<br>"
                     f"Reported CN: {edge.copy_count:g}")
    for kind, (xs, ys, mx, my, hover) in grouped.items():
        if not xs:
            continue
        fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", name=kind,
                                 line=dict(color=_COLORS[kind], width=1.6),
                                 hoverinfo="skip", legendgroup=kind))
        fig.add_trace(go.Scatter(x=mx, y=my, mode="markers", showlegend=False,
                                 legendgroup=kind,
                                 marker=dict(size=6, color=_COLORS[kind]),
                                 text=hover, hovertemplate="%{text}<extra></extra>"))
    fig.add_trace(go.Scatter(
        x=[p[0] for p in positions.values()], y=[p[1] for p in positions.values()],
        text=[escape(v.token) + (" (unknown / external)" if v.external else "")
              for v in positions], mode="markers", name="Vertex",
        marker=dict(color="#425462", size=6), hovertemplate="%{text}<extra></extra>"))
    fig.update_layout(
        height=min(820, max(340, 125 + 96 * len(lanes))),
        margin=dict(l=80, r=20, t=10, b=35),
        xaxis=dict(range=[-0.03, 1.03], visible=False),
        yaxis=dict(tickmode="array", tickvals=[-i for i in range(len(lanes))],
                   ticktext=[escape(label) for label in labels], zeroline=False,
                   showgrid=False),
        legend=dict(orientation="h", y=-0.08))
    return fig


def preview_edges(edges: tuple[GraphEdge, ...], limit: int = _PLOT_LIMIT) -> tuple[GraphEdge, ...]:
    # Preserve some edges of every selected type, rather than spending the
    # whole preview limit on the sequence section of a large AA file.
    if len(edges) <= limit:
        return edges
    kinds = tuple(k for k in EDGE_TYPES if any(e.kind == k for e in edges))
    chosen = set()
    for kind in kinds:
        for i in [i for i, e in enumerate(edges) if e.kind == kind][:limit // len(kinds)]:
            chosen.add(i)
    for i in range(len(edges)):
        if len(chosen) == limit:
            break
        chosen.add(i)
    return tuple(edges[i] for i in sorted(chosen))


@st.cache_data(show_spinner=False)
def _parse(text: str, assembly: str):
    return parse_graph(text, assembly=assembly)


def show_graph_explorer(project=None) -> None:
    st.subheader("Breakpoint graph")
    st.caption("Inspect caller-reported edges independently of reconstructed paths.")
    if project:
        text, filename, assembly = project["graph_text"], project["graph_name"], project["assembly"]
    else:
        mode = st.radio("Graph data", ["Synthetic demonstration", "Upload graph file", "Local graph file"],
                        horizontal=True, key="graph_source_mode")
        if mode == "Synthetic demonstration":
            text, filename, assembly = DEMO_GRAPH, "synthetic.graph.txt", "Synthetic"
            st.info("Invented graph for software testing, not biological evidence.")
        else:
            assembly = st.selectbox("Source reference assembly", ["Unspecified", "GRCh38", "GRCh37", "Other"],
                                    key="graph_assembly")
            try:
                if mode == "Upload graph file":
                    uploaded = st.file_uploader("AA graph text file", type=["txt", "graph"], key="graph_upload")
                    if uploaded is None:
                        return
                    raw, filename = uploaded.getvalue(), uploaded.name
                else:
                    value = st.text_input("Path to AA graph text file", key="graph_local_path")
                    if not value.strip():
                        return
                    p = Path(value).expanduser()
                    with p.open("rb") as handle:
                        raw = handle.read(_LIMIT + 1)
                    filename = p.name
                if len(raw) > _LIMIT:
                    raise ValueError("Graph file exceeds the 20 MiB explorer limit.")
                text = raw.decode("utf-8-sig")
            except (OSError, UnicodeError, ValueError) as exc:
                st.error(f"Cannot read graph file: {exc}")
                return
    try:
        graph = _parse(text, assembly)
    except ValueError as exc:
        st.error(f"Invalid AA graph: {exc}")
        return
    st.caption(f"Source: {filename} · Caller: AmpliconArchitect format · Reference: {assembly}")
    count = Counter(e.kind for e in graph.edges)
    for col, kind in zip(st.columns(4), EDGE_TYPES):
        col.metric(kind.capitalize(), count[kind])
    if not graph.edges:
        st.info("No graph edges were reported. This does not establish ecDNA absence.")
        return
    st.caption("The graph is caller-reported; edge support has not been independently checked against reads.")
    chromosomes = sorted({v.chrom for e in graph.edges for v in (e.start, e.end) if not v.external})
    categories = st.multiselect("Edge types", EDGE_TYPES, default=list(EDGE_TYPES), key="graph_types")
    selected = st.selectbox("Chromosome (either endpoint)", ["All", *chromosomes], key="graph_chrom")
    matches = tuple(e for e in graph.edges if e.kind in categories
                    and (selected == "All" or any(not v.external and v.chrom == selected
                                                  for v in (e.start, e.end))))
    st.caption(f"{len(matches):,} matching edges of {len(graph.edges):,} in original report.")
    if not matches:
        st.info("No edges match the selected filters.")
    else:
        # Keep plots bounded without hiding additional edges from the table/export.
        plotted = preview_edges(matches)
        st.caption("Schematic lanes show sorted vertex order, not physical genomic distances. "
                   f"Showing {len(plotted):,} matching edges in the graph, with each selected edge type represented; table includes all {len(matches):,}.")
        st.plotly_chart(make_graph_figure(plotted), use_container_width=True, key="graph_plot")
        rows = pd.DataFrame(edge_rows(replace(graph, edges=matches)))
        st.dataframe(rows, hide_index=True)
    full = pd.DataFrame(edge_rows(graph)).assign(assembly=assembly, source_file=filename)
    st.download_button("Download all reported edges (TSV)", full.to_csv(index=False, sep="\t"),
                       "amplicon_graph_edges.tsv", mime="text/tab-separated-values", key="graph_download")
    st.caption("Position -1 denotes an external/unknown endpoint. Reported size is retained "
               "separately from inclusive coordinate span; decimal support values are not rounded "
               "or interpreted as independently observed read counts.")

    from genomeloom.graph_read_evidence import graph_choices, graph_text_sha256
    from genomeloom.graph_evidence_view import show_graph_junction_selector
    show_graph_junction_selector(
        graph_choices(matches), graph_file=filename, graph_digest=graph_text_sha256(text),
        assembly=assembly, prefix="graph_junction", project=project,
    )
