"""Interactive inspection of a deduplicated candidate's retained alignment pair."""
from __future__ import annotations

import json

import pandas as pd
import streamlit as st

from genomeloom.read_evidence_plot import (
    alignment_detail_rows, make_read_pair_figure, read_pair_geometry,
)


def show_read_pair_explorer(result: dict, *, key_prefix: str) -> None:
    if not result["support"]:
        return
    st.subheader("Inspect candidate read")
    by_key = {(r["read_group"], r["read_name"]): r for r in result["support"]}
    if len(by_key) != len(result["support"]):
        st.error("Candidate read keys are not unique; cannot select an unambiguous record.")
        return
    key = st.selectbox("Read key (read group / read name)", tuple(by_key),
                       format_func=lambda k: f"{k[0] or '(no read group)'} / {k[1]}",
                       key=f"{key_prefix}_selected_read")
    row = by_key[key]
    try:
        pair = read_pair_geometry(row, result["endpoint_A"], result["endpoint_B"])
    except (ValueError, KeyError, TypeError) as exc:
        st.error(f"Cannot visualise selected candidate: {exc}")
        return

    status = ("Both detailed record geometries observed" if row["evidence"] ==
              "SA_link_and_partner_geometry_observed" else "One partner is an SA-only span")
    st.caption(f"{status} · Inferred full query length {pair.read_length:,} bp · "
               f"Haplotype: {row['haplotype']} · {row['n_matching_direct_links']} matching direct link(s) · "
               f"Query traversal {pair.early_anchor} → {pair.late_anchor}")
    if pair.ambiguous:
        st.warning("Both endpoint assignments satisfy the selected tolerance; "
                   "the plot shows the retained assignment, not a uniquely determined traversal.")
    view = st.radio("Query span view", ("Whole read", "Junction detail"),
                    horizontal=True, key=f"{key_prefix}_span_view")
    flank = None
    if view == "Junction detail":
        flank = st.selectbox("Flank on each side of the junction (bp)",
                             (100, 500, 2000, 10000), index=1, key=f"{key_prefix}_flank")
    st.plotly_chart(make_read_pair_figure(pair, flank), use_container_width=True,
                    key=f"{key_prefix}_pair_plot")
    st.caption("Teal = forward reference strand; purple = reverse reference strand. "
               "A hatched bar denotes approximate SA-reported geometry; the amber mark denotes "
               "the query gap, overlap or zero-width join. Hover for coordinates and MAPQ.")
    st.caption("The horizontal axis follows the original unclipped read, including hard-clipped "
               "coordinates. Spans may contain insertions/deletions and unused portions of the "
               "axis may contain other alignments. Only the retained pair is displayed; "
               "it is not a full read alignment, base-level realignment, or a phased amplicon path.")
    details = alignment_detail_rows(pair)
    st.dataframe(pd.DataFrame(details), hide_index=True)
    st.caption("Reference positions are 1-based inclusive; query positions are 0-based half-open. "
               "The signed endpoint delta is reported position minus the requested anchor.")
    with st.expander("Selected CIGARs and original SA summary"):
        st.text(f"Earlier ({row['early_coordinate_basis']}):")
        st.code(row["early_cigar"], language=None)
        st.text(f"Later ({row['late_coordinate_basis']}):")
        st.code(row["late_cigar"], language=None)
        st.text("Original selected partner SA CIGAR:")
        st.code(row["partner_SA_cigar"], language=None)
        st.caption(f"SA MAPQ: {row['partner_SA_mapq']} · "
                   f"Terminal indel in SA summary: {row['partner_SA_terminal_indel']}. "
                   "The raw tag is not assumed to be a detailed partner record.")
    payload = dict(source_bam=result["source_bam"], declared_sample=result["declared_sample"],
                   declared_assembly=result["declared_assembly"], endpoint_A=result["endpoint_A"],
                   endpoint_B=result["endpoint_B"], settings=result["settings"],
                   read_evidence=row, alignment_details=details,
                   query_view=dict(flank_bp=flank, join_bounds=list(pair.join_bounds)),
                   scope="Selected candidate pair geometry only; no realignment or ecDNA confirmation.")
    if "graph_junction" in result:
        payload["graph_junction"] = result["graph_junction"]
    st.download_button("Download selected read inspection (JSON)",
                       json.dumps(payload, indent=2), "selected_read_inspection.json",
                       mime="application/json", key=f"{key_prefix}_selected_download")
