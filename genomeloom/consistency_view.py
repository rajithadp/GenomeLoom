"""Paired AA cycles / breakpoint graph consistency inspection."""
from __future__ import annotations

from pathlib import Path

import pandas as pd
import streamlit as st

from genomeloom.amplicons import parse_cycles
from genomeloom.breakpoint_graph import DEMO_GRAPH, parse_graph
from genomeloom.graph_consistency import GraphIndex, audit_path

_LIMIT = 20 * 1024 * 1024

# Matching invented inputs: one tiled fragment, one exact fragment, and
# available graph junctions for both a cyclic and a linear traversal.
DEMO_PAIRED_CYCLES = """Segment\t1\tchr11\t1000000\t1209999
Segment\t2\tchr8\t2000000\t2159999
Cycle=1;Copy_count=3;Segments=1+,2+
Cycle=2;Copy_count=2;Segments=0+,1+,2+,0-
"""
DEMO_PAIRED_GRAPH = DEMO_GRAPH + (
    "source\tchr8:-1-->chr8:2159999+\t2\t0.0001\tNone\tNone\n"
)


@st.cache_data(show_spinner=False)
def _load_pair(cycles_text, graph_text, assembly):
    cycles = parse_cycles(cycles_text, source="AmpliconArchitect", assembly=assembly)
    graph = parse_graph(graph_text, assembly=assembly)
    return cycles, graph


@st.cache_data(show_spinner=False)
def _summaries(cycles_text, graph_text, assembly, filename):
    cycles, graph = _load_pair(cycles_text, graph_text, assembly)
    idx = GraphIndex(graph)
    return [audit_path(idx, filename, path)[0] for path in cycles.paths]


def _read_local(value):
    path = Path(value).expanduser()
    with path.open("rb") as f:
        raw = f.read(_LIMIT + 1)
    return _decode(raw), path.name


def _decode(raw):
    if len(raw) > _LIMIT:
        raise ValueError("Each paired input must be at most 20 MiB.")
    return raw.decode("utf-8-sig")


def _provenance(df, cycles_name, graph_name, assembly):
    return df.assign(cycles_file=cycles_name, graph_file=graph_name,
                     reference_assembly=assembly,
                     check_scope="Reported coordinate tiling and edge existence only")


def _download(label, frame, name, key):
    st.download_button(label, frame.to_csv(index=False, sep="\t"), name,
                       mime="text/tab-separated-values", key=key)


def show_consistency_explorer(flow_only=False, report_only=False, feature_only=False, project=None, selected_path_id=None, visual_only=False):
    if visual_only:
        report_only=True
        st.subheader("Integrated multilayer visualisation")
    elif feature_only:
        st.subheader("External classifier features")
    elif report_only:
        st.subheader("Integrated amplicon evidence report")
    elif flow_only:
        st.subheader("Copy-number flow consistency")
        st.caption("Compare path copy-number demand with caller-reported capacity across the paired graph.")
        st.warning("This is an allocation audit, not a reconstruction algorithm, read-level check, "
                   "or determination of physical ecDNA localization.")
    else:
        st.subheader("Graph-to-path consistency")
        st.caption("Compare reported paths to sequence edges and oriented junctions in a paired AA graph.")
        st.warning("These checks address exact coordinate tiling and edge existence only. "
                   "They do not test copy-number flow, verify sequencing reads, "
                   "or establish physical ecDNA localization.")
    if project:
        cycles_text, graph_text = project["cycles_text"], project["graph_text"]
        cycles_name, graph_name, assembly = project["cycles_name"], project["graph_name"], project["assembly"]
    else:
        modes = (["Local paired files", "Upload paired files"] if feature_only else
                 ["Synthetic demonstration", "Upload paired files", "Local paired files"])
        mode = st.radio("Paired input", modes, horizontal=True,
                        key="feature_pair_mode" if feature_only else "consistency_source_mode")
        if mode == "Synthetic demonstration":
            cycles_text, graph_text = DEMO_PAIRED_CYCLES, DEMO_PAIRED_GRAPH
            cycles_name, graph_name, assembly = "synthetic_cycles.txt", "synthetic_graph.txt", "Synthetic"
            st.info("Invented matching files for software demonstration.")
        else:
            assembly = st.selectbox("Reference assembly for both inputs",
                                    ["Unspecified","GRCh37","GRCh38","Other"],
                                    key="consistency_assembly")
            st.caption("Use files from the same amplicon, sample and reference assembly. "
                       "GenomeLoom does not infer pairing or reference equivalence.")
            try:
                if mode == "Upload paired files":
                    a = st.file_uploader("AA cycles file", type=["txt","cycles"], key="consistency_cycles_upload")
                    b = st.file_uploader("AA graph file", type=["txt","graph"], key="consistency_graph_upload")
                    if a is None or b is None:
                        return
                    cycles_text, cycles_name = _decode(a.getvalue()), a.name
                    graph_text, graph_name = _decode(b.getvalue()), b.name
                else:
                    a = st.text_input("Path to AA cycles file", key="consistency_cycles_local")
                    b = st.text_input("Path to AA graph file", key="consistency_graph_local")
                    if not a.strip() or not b.strip():
                        return
                    cycles_text, cycles_name = _read_local(a)
                    graph_text, graph_name = _read_local(b)
            except (OSError, UnicodeError, ValueError) as exc:
                st.error(f"Cannot read paired files: {exc}")
                return
            if not (cycles_name.endswith("cycles.txt") and graph_name.endswith("graph.txt")
                    and cycles_name[:-len("cycles.txt")] == graph_name[:-len("graph.txt")]):
                st.warning("File names do not follow a common AA amplicon prefix. "
                           "Confirm they are the intended pair; names alone cannot prove pairing.")
    try:
        cycles, graph = _load_pair(cycles_text, graph_text, assembly)
        if not flow_only and not report_only and not feature_only:
            summaries = _summaries(cycles_text, graph_text, assembly, cycles_name)
    except ValueError as exc:
        st.error(f"Cannot compare paired inputs: {exc}")
        return
    st.caption(f"Cycles: {cycles_name} · Graph: {graph_name} · Reference: {assembly}")
    if feature_only:
        from genomeloom.classifier_feature_view import show_classifier_features
        show_classifier_features(cycles, cycles_text, graph_text, cycles_name, graph_name, assembly, project=project, selected_path_id=selected_path_id)
        return
    if report_only:
        from genomeloom.integrated_report_view import show_integrated_report
        show_integrated_report(cycles, cycles_text, graph_text, cycles_name, graph_name, assembly,
                               project=project, selected_path_id=selected_path_id, visual_only=visual_only)
        return
    if flow_only:
        from genomeloom.flow_view import show_flow_results
        show_flow_results(cycles, graph, cycles_name, graph_name, assembly)
        return
    if not summaries:
        st.info(f"No reconstructed paths reported. The paired graph has {len(graph.edges):,} edges. "
                "No structural path comparison is possible; this is not evidence of ecDNA absence.")
        return
    n_consistent = sum(row["graph_consistent"] for row in summaries)
    a, b, c = st.columns(3)
    a.metric("Reported paths", len(summaries))
    b.metric("Consistent under these checks", n_consistent)
    c.metric("With discrepancies", len(summaries)-n_consistent)
    full_summary = pd.DataFrame(summaries)
    st.dataframe(full_summary.drop(columns=["file"]), hide_index=True)
    _download("Download path consistency summary", _provenance(full_summary, cycles_name, graph_name, assembly),
              "graph_path_summary.tsv", "consistency_summary_download")
    by_id = {p.id:p for p in cycles.paths}
    choice = selected_path_id if selected_path_id is not None else st.selectbox("Path to inspect", list(by_id),
                          format_func=lambda i: f"Path {i} — {by_id[i].topology}",
                          key="consistency_path_id")
    row, fragments, junctions = audit_path(GraphIndex(graph), cycles_name, by_id[choice])
    if row["graph_consistent"]:
        st.success("All tested fragment mappings and junctions are present in this graph.")
    else:
        st.warning("One or more tested mappings or junctions are missing or ambiguous. "
                   "Check input pairing and caller conventions before drawing conclusions.")
    st.markdown("**Fragment-to-sequence mapping**")
    ff = pd.DataFrame(fragments)
    st.dataframe(ff.drop(columns=["file","path_id"]), hide_index=True)
    _download("Download selected fragment checks", _provenance(ff, cycles_name, graph_name, assembly),
              f"path_{choice}_fragment_checks.tsv", "consistency_fragments_download")
    st.markdown("**Oriented junction checks**")
    jj = pd.DataFrame(junctions)
    st.caption("Graph line numbers and candidate values identify matching reported edges, "
               "not independently verified support. Multiple matches are retained without assigning a unique edge.")
    st.dataframe(jj.drop(columns=["file","path_id"]), hide_index=True)
    _download("Download selected junction checks", _provenance(jj, cycles_name, graph_name, assembly),
              f"path_{choice}_junction_checks.tsv", "consistency_junctions_download")

    from genomeloom.graph_read_evidence import path_choices, graph_text_sha256
    from genomeloom.graph_evidence_view import show_graph_junction_selector
    show_graph_junction_selector(
        path_choices(graph.edges, junctions), graph_file=graph_name,
        graph_digest=graph_text_sha256(graph_text), assembly=assembly, prefix="path_junction",
        cycles_file=cycles_name, cycles_digest=graph_text_sha256(cycles_text),
        path_graph_consistent=row["graph_consistent"], project=project,
    )

    from genomeloom.path_evidence_view import show_path_evidence
    show_path_evidence(graph, by_id[choice], graph_file=graph_name,
                       graph_digest=graph_text_sha256(graph_text), cycles_file=cycles_name,
                       cycles_digest=graph_text_sha256(cycles_text), assembly=assembly, project=project)
