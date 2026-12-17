"""Streamlit interface for local indexed BAM junction evidence."""
from __future__ import annotations

import json
from hashlib import sha256
from pathlib import Path
import pandas as pd
import streamlit as st

from genomeloom.junction_evidence import Endpoint, Settings, scan_bam


def show_evidence_explorer(graph_junction: dict | None = None, *,
                           key_prefix: str = "junction_evidence") -> None:
    result_key = f"{key_prefix}_result"
    if graph_junction is not None:
        previous = st.session_state.get(result_key)
        if previous is not None and previous.get("graph_junction_selection") != graph_junction:
            st.session_state.pop(result_key, None)
    if graph_junction is None:
        st.header("Breakpoint read evidence")
    else:
        st.markdown("**Inspect selected graph junction in BAM**")
    st.caption("Inspect direct supplementary-alignment (SA) links in an indexed local long-read BAM.")
    st.warning("Candidate alignment evidence only: no sequence realignment, variant calling, "
               "allele-frequency estimate, or proof of physical ecDNA. A zero count does not "
               "establish absence of a variant.")
    form_key = f"{key_prefix}_form"
    if graph_junction is not None:
        # A new graph, edge, origin or path occurrence requires new declarations
        # and a fresh compatibility confirmation.
        form_key += "_" + sha256(json.dumps(graph_junction, sort_keys=True).encode()).hexdigest()
    with st.form(form_key):
        local = st.text_input("Local indexed BAM path", placeholder="sample.bam")
        assembly = st.text_input("Declared reference assembly", placeholder="GRCh38")
        sample = st.text_input("Declared sample", placeholder="Sample ID")
        if graph_junction is None:
            st.caption("Enter the included reference base adjacent to the junction (1-based). "
                       "L = left reference end, R = right reference end; these are not read strands.")
            a, b = st.columns(2)
            with a:
                st.markdown("**Endpoint A**")
                ca = st.text_input("Chromosome A", value="chr8")
                pa = st.number_input("Position A (1-based)", min_value=1, value=1, step=1)
                sa = st.selectbox("Reference end A", ["L", "R"])
            with b:
                st.markdown("**Endpoint B**")
                cb = st.text_input("Chromosome B", value="chr8")
                pb = st.number_input("Position B (1-based)", min_value=1, value=1, step=1)
                sb = st.selectbox("Reference end B", ["R", "L"])
        else:
            graph_sample = graph_junction.get("project_sample")
            if graph_sample is None:
                graph_sample = st.text_input("Declared graph sample", placeholder="Sample ID")
            else:
                st.caption("Loaded project sample: " + graph_sample)
            ca, pa, sa = (graph_junction[f"endpoint_a_{k}"] for k in ("chrom", "pos1", "side"))
            cb, pb, sb = (graph_junction[f"endpoint_b_{k}"] for k in ("chrom", "pos1", "side"))
            st.caption("Endpoints are locked to the selected graph record and coordinate origin. "
                       "Graph sample and BAM sample declarations must match exactly.")
        with st.expander("Evidence settings"):
            x, y = st.columns(2)
            with x:
                tolerance = st.number_input("Endpoint tolerance (bp)", min_value=0, max_value=100000,
                                            value=100, step=10)
                window = st.number_input("Fetch window radius (bp)", min_value=0, max_value=100000,
                                         value=1000, step=100)
                min_mapq = st.number_input("Minimum MAPQ", min_value=0, max_value=254, value=20)
            with y:
                min_aligned = st.number_input("Minimum aligned bases (M, =, X)", min_value=1, value=100)
                max_gap = st.number_input("Maximum query gap (bp)", min_value=0, value=200)
                max_overlap = st.number_input("Maximum query overlap (bp)", min_value=0, value=100)
            st.caption("Numerical review settings, not calibrated sensitivity or specificity thresholds. "
                       "MAPQ 255 is treated as unavailable.")
        confirmed = st.checkbox("I confirm that the endpoint coordinates and this BAM refer to the same "
                                "sample and reference assembly.")
        submitted = st.form_submit_button("Inspect junction")
    if submitted:
        st.session_state.pop(result_key, None)
        if not (confirmed and assembly.strip() and sample.strip()):
            st.error("Declare the sample and assembly and confirm input compatibility before scanning.")
            return
        if graph_junction is not None and (
            assembly.strip() != graph_junction["graph_assembly"]
            or not graph_sample.strip() or graph_sample.strip() != sample.strip()
        ):
            st.error("Graph and BAM sample and reference assembly declarations must match exactly.")
            return
        try:
            settings = Settings(tolerance=int(tolerance), window=int(window), min_mapq=int(min_mapq),
                                min_aligned_bases=int(min_aligned), max_query_gap=int(max_gap),
                                max_query_overlap=int(max_overlap))
            with st.spinner("Inspecting indexed endpoint windows…"):
                result = scan_bam(local, Endpoint(ca.strip(), int(pa), sa),
                                  Endpoint(cb.strip(), int(pb), sb), settings)
        except (OSError, ValueError, RuntimeError) as exc:
            st.error(f"Cannot inspect junction: {exc}")
            return
        result.update(source_bam=Path(local).name, declared_assembly=assembly.strip(),
                      declared_sample=sample.strip())
        if graph_junction is not None:
            result["graph_junction"] = dict(graph_junction, declared_graph_sample=graph_sample.strip())
            # Retain the selector identity separately from scan-specific declarations.
            result["graph_junction_selection"] = graph_junction
        st.session_state[result_key] = result
    result = st.session_state.get(result_key)
    if result is None:
        return
    aa, bb = result["endpoint_A"], result["endpoint_B"]
    st.caption(f"Last completed scan: {result['source_bam']} · {result['declared_sample']} · "
               f"{result['declared_assembly']} (user declarations) · "
               f"{aa['chrom']}:{aa['pos1']:,} {aa['side']} ↔ "
               f"{bb['chrom']}:{bb['pos1']:,} {bb['side']}")
    if graph_junction is not None:
        st.caption(f"Graph: {graph_junction['graph_file']} · line {graph_junction['graph_line']} · "
                   f"{graph_junction['graph_coordinate_origin']} · "
                   "Sample/assembly compatibility is user-declared, not independently established.")
        with st.expander("Graph junction provenance"):
            st.json(result["graph_junction"])
    st.caption("Exact contig names required. Input edits apply only after running Inspect junction again.")
    found = result["n_supporting_read_keys"]
    partner = result["n_partner_geometry_observed"]
    c1, c2, c3 = st.columns(3)
    c1.metric("Candidate read keys", found)
    c2.metric("Partner geometry observed", partner)
    c3.metric("SA link only", found - partner)
    st.subheader("Endpoint-window inspection")
    st.dataframe(pd.DataFrame(result["windows"]), hide_index=True)
    if any(w["mapped_records"] == 0 for w in result["windows"]):
        st.warning("At least one endpoint window contains no mapped alignment records in this BAM. "
                   "Do not interpret the count as evidence against the junction.")
    elif found == 0:
        st.info("No direct SA links met the selected filters. This does not exclude other read evidence.")
    st.caption("SA CIGARs may be condensed alignment summaries. Candidate endpoints from SA-only "
               "links are reported span boundaries, not exact matched-base endpoints. If a detailed "
               "partner record has the same eligible geometry, its own CIGAR is used instead.")
    st.caption("Window counts are overlapping alignment records, not depth or independent reads. "
               "Candidate counts are deduplicated by read group and read name; one best link per key "
               "is displayed (partner geometry first, then endpoint deviation, query gap and MAPQ).")
    if result["support"]:
        st.subheader("Candidate read evidence")
        frame = pd.DataFrame(result["support"])
        prominent = ["read_name", "read_group", "haplotype", "evidence", "n_matching_direct_links",
                     "endpoint_geometry_basis", "query_direction", "endpoint_A_delta_bp", "endpoint_B_delta_bp",
                     "query_gap_bp", "early_mapq", "late_mapq"]
        st.dataframe(frame[prominent + [x for x in frame.columns if x not in prominent]], hide_index=True)
        export = (frame.assign(**result["graph_junction"],
                               source_bam=result["source_bam"],
                               declared_sample=result["declared_sample"],
                               declared_assembly=result["declared_assembly"])
                  if graph_junction is not None else frame)
        st.download_button("Download candidate read table (TSV)", export.to_csv(index=False, sep="\t"),
                           "junction_candidate_reads.tsv", mime="text/tab-separated-values")
        from genomeloom.read_evidence_view import show_read_pair_explorer
        show_read_pair_explorer(result, key_prefix=key_prefix)
    with st.expander("Settings and scan diagnostics"):
        st.json({"settings": result["settings"], "diagnostics": result["diagnostics"]})
    st.download_button("Download complete scan report (JSON)",
                       json.dumps(result, indent=2), "junction_evidence.json", mime="application/json")
    st.caption("SA link only = an eligible fetched record's SA tag describes a matching alignment. "
               "Partner geometry observed = a matching eligible alignment record is also present in "
               "the scanned windows. Neither label verifies its sequence, uniqueness, intervening "
               "alignments, or physical ecDNA. Paired, secondary, duplicate and QC-failed records are "
               "excluded; unsupported record CIGARs and unavailable MAPQ are skipped.")
