"""Embedded selector for graph- and path-derived read evidence."""
from __future__ import annotations

import streamlit as st

from genomeloom.evidence_view import show_evidence_explorer
from genomeloom.graph_read_evidence import ORIGINS, JunctionChoice, junction_provenance


def show_graph_junction_selector(choices: tuple[JunctionChoice, ...], *,
                                 graph_file: str, graph_digest: str, assembly: str,
                                 prefix: str, cycles_file: str | None = None,
                                 cycles_digest: str | None = None,
                                 path_graph_consistent: bool | None = None, project=None) -> None:
    """Select a reported edge, convert with declared origin, inspect in place."""
    if not st.checkbox("Inspect a reported discordant junction in BAM", key=f"{prefix}_enabled"):
        return
    if not choices:
        st.info("No selectable discordant internal junctions. Source edges, concordant "
                "edges and identical oriented endpoints cannot be inspected here.")
        return
    # Scope the selected edge to the current decoded input and path occurrences.
    chosen = st.selectbox(
        "Reported graph junction", choices, index=None,
        format_func=lambda choice: choice.label, key=f"{prefix}_choice",
        placeholder="Choose an edge or path occurrence",
    )
    if chosen is None:
        return
    if chosen not in choices:
        st.warning("Select a junction from the current input.")
        return
    edge = chosen.edge
    st.caption(f"Reported edge: {edge.start.token} ↔ {edge.end.token} · "
               f"copy count {edge.copy_count:g} · reported read-pair value {edge.reported_read_pairs:g}. "
               "Caller values are not independent BAM read counts.")
    if chosen.path_id is not None:
        st.caption(f"Path {chosen.path_id} · {chosen.check_type} · occurrence {chosen.order}. "
                   f"Matching graph records: {chosen.n_matching_edges}. "
                   "This association describes a reported path, not a verified molecule.")
    st.caption("Edges with identical oriented endpoints are indistinguishable by this scan, "
               "even when they have different reported copy counts or homology fields.")
    if project:
        origin = project["origin"]
        st.caption("Loaded project AA origin: " + (origin or "Unspecified"))
    else:
        origin = st.selectbox("Graph coordinate origin", ORIGINS, index=None,
                              placeholder="Declare origin from caller provenance", key=f"{prefix}_origin")
    if origin is None:
        st.info("Choose the coordinate origin explicitly; it is not inferred from graph sizes.")
        return
    try:
        prov = junction_provenance(
            chosen, origin, graph_file=graph_file, graph_digest=graph_digest,
            assembly=assembly, cycles_file=cycles_file, cycles_digest=cycles_digest,
            path_graph_consistent=path_graph_consistent,
        )
    except ValueError as exc:
        st.error(f"Cannot transfer graph junction: {exc}")
        return
    st.caption(f"BAM endpoints (1-based included reference bases): "
               f"{prov['endpoint_a_chrom']}:{prov['endpoint_a_pos1']:,} {prov['endpoint_a_side']} ↔ "
               f"{prov['endpoint_b_chrom']}:{prov['endpoint_b_pos1']:,} {prov['endpoint_b_side']}")
    if assembly == "Synthetic":
        st.info("The invented demonstration graph can preview endpoint transfer only. "
                "Load a local or uploaded graph paired with the intended BAM to scan reads.")
        return
    if assembly not in ("GRCh37", "GRCh38"):
        st.warning("Select an explicit GRCh37 or GRCh38 graph reference assembly before scanning. "
                   "Other assemblies are not supported by this integrated view yet.")
        return
    if project:
        prov.update(project_id=project["id"], project_sample=project["sample"])
    show_evidence_explorer(prov, key_prefix=f"{prefix}_scan")
