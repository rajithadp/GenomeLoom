"""Bounded path-wide read evidence with explicit scan scope and provenance."""
from __future__ import annotations

from hashlib import sha256
import json

import pandas as pd
import streamlit as st

from genomeloom.graph_read_evidence import ORIGINS
from genomeloom.junction_evidence import Settings
from genomeloom.path_read_evidence import plan_path_evidence, profile_path_evidence
from genomeloom.read_evidence_view import show_read_pair_explorer


def _frame(rows):
    frame = pd.DataFrame([{k: ";".join(map(str, v)) if isinstance(v, list) else v
                           for k, v in r.items() if k != "result"} for r in rows])
    prominent = ["occurrence_id", "check_type", "order", "vertex_a", "vertex_b",
                 "scan_id", "endpoint_A", "endpoint_B", "plan_status", "scan_status",
                 "evidence_status", "coverage_status", "n_candidate_read_keys",
                 "n_partner_geometry_observed", "n_SA_only", "mapped_A", "mapped_B",
                 "eligible_A", "eligible_B", "error"]
    first = [k for k in prominent if k in frame.columns]
    return frame[first + [k for k in frame.columns if k not in first]]


def show_path_evidence(graph, path, *, graph_file, graph_digest, cycles_file, cycles_digest, assembly, project=None):
    prefix = "path_profile"
    if not st.checkbox("Profile read evidence across this path", key=prefix+"_enabled"):
        return
    st.subheader("Path-wide junction read evidence")
    st.caption("Inspect each distinct eligible oriented endpoint pair once, retaining its path occurrences "
               "and all matching discordant graph lines, including closure.")
    st.warning("Separate junction scans do not show that the same molecule spans a complete path. "
               "Zero candidates, absent coverage and unscannable junctions are not evidence of ecDNA absence.")
    if project:
        origin = project["origin"]
        st.caption("Loaded project AA origin: " + (origin or "Unspecified"))
    else:
        origin = st.selectbox("Path profile graph coordinate origin", ORIGINS, index=None, key=prefix+"_origin")
    if origin is None:
        return
    plan = plan_path_evidence(graph, path, origin, cycles_file=cycles_file)
    provenance = dict(graph_file=graph_file, graph_text_sha256=graph_digest,
                      cycles_file=cycles_file, cycles_text_sha256=cycles_digest,
                      graph_assembly=assembly, graph_coordinate_origin=origin, path_id=path.id)
    if project:
        provenance.update(project_id=project["id"], project_sample=project["sample"])
    identity = sha256(json.dumps(provenance, sort_keys=True).encode()).hexdigest()
    result_key = prefix+"_result"
    previous = st.session_state.get(result_key)
    if previous is not None and previous["selection"] != provenance:
        st.session_state.pop(result_key, None)
    a, b, c = st.columns(3)
    a.metric("Audited junction checks", len(plan["occurrences"]))
    b.metric("Eligible occurrences", sum(r["scan_id"] is not None for r in plan["occurrences"]))
    c.metric("Unique junction scans planned", len(plan["scans"]))
    if not plan["path_summary"]["graph_consistent"]:
        st.warning("Structural audit has discrepancies. Only matched eligible junctions can be inspected; "
                   "unmapped fragment interiors may not appear in the check list.")
    with st.expander("Junction scan plan and exclusions"):
        st.dataframe(_frame(plan["occurrences"]), hide_index=True)
    if not plan["scans"]:
        st.info("No eligible distinct junctions under this origin.")
        return
    if assembly == "Synthetic":
        st.info("Invented demonstration: preview the scan plan only. Load the intended paired inputs and BAM.")
        return
    if assembly not in ("GRCh37", "GRCh38"):
        st.warning("Declare GRCh37 or GRCh38 for the paired inputs before scanning.")
        return
    with st.form(prefix+"_form_"+identity):
        bam = st.text_input("Path profile local indexed BAM path")
        graph_sample = project["sample"] if project else st.text_input("Path profile declared paired-input sample")
        sample = st.text_input("Path profile declared BAM sample")
        bam_assembly = st.selectbox("Path profile BAM assembly", ["Unspecified","GRCh37","GRCh38"])
        with st.expander("Path profile evidence settings"):
            a, b = st.columns(2)
            with a:
                tolerance = st.number_input("Profile endpoint tolerance (bp)", 0, 100000, 100)
                window = st.number_input("Profile fetch window radius (bp)", 0, 100000, 1000)
                mapq = st.number_input("Profile minimum MAPQ", 0, 254, 20)
            with b:
                aligned = st.number_input("Profile minimum aligned bases", min_value=1, value=100)
                gap = st.number_input("Profile maximum query gap (bp)", min_value=0, value=200)
                overlap = st.number_input("Profile maximum query overlap (bp)", min_value=0, value=100)
            limit = st.number_input("Maximum unique junction scans", 1, 500, 50)
            st.caption("Numerical review settings, not biological significance thresholds. "
                       "Each scan retains the existing 50,000-record limit per endpoint window.")
        confirmed = st.checkbox("Confirm paired cycles, graph and BAM refer to the same sample and reference assembly")
        submitted = st.form_submit_button("Run path-wide evidence profile")
    if submitted:
        st.session_state.pop(result_key, None)
        if not confirmed or not sample.strip() or sample.strip() != graph_sample.strip() or bam_assembly != assembly:
            st.error("Confirm input compatibility; paired-input and BAM sample and assembly declarations must match.")
            return
        try:
            settings = Settings(tolerance=int(tolerance), window=int(window), min_mapq=int(mapq),
                                min_aligned_bases=int(aligned), max_query_gap=int(gap), max_query_overlap=int(overlap))
            bar = st.progress(0, text="Scanning distinct junctions")
            try:
                report = profile_path_evidence(plan, bam, settings, max_unique_junctions=int(limit),
                                                progress=lambda i,n: bar.progress(i/n, text=f"Junctions processed: {i}/{n}"))
            finally:
                bar.empty()
        except (OSError, ValueError, RuntimeError, ImportError) as exc:
            st.error(f"Cannot profile path: {exc}")
            return
        report.update(selection=provenance, declared_sample=sample.strip(),
                      declared_assembly=bam_assembly, declared_graph_sample=graph_sample.strip())
        st.session_state[result_key] = report
    report = st.session_state.get(result_key)
    if report is None:
        return
    st.caption(f"Last completed run: {report['source_bam']} · {report['declared_sample']} · "
               f"{report['declared_assembly']} · path {path.id}. Input edits apply after a new run.")
    t = report["totals"]
    a,b,c,d = st.columns(4)
    a.metric("Completed unique scans", f"{t['n_completed']}/{t['n_unique_junctions']}")
    b.metric("Partner observed", t["n_observed_partner_junctions"])
    c.metric("SA-only junctions", t["n_SA_only_junctions"])
    d.metric("No candidates detected", t["n_no_candidate_junctions"])
    if t["n_failed"] or t["n_endpoint_unavailable"]:
        st.warning(f"{t['n_failed']} scan failure(s); {t['n_endpoint_unavailable']} endpoint pair(s) "
                   "outside the BAM reference dictionary. No candidate count assigned to these pairs.")
    st.caption(f"Across completed scans: {t['n_unique_candidate_keys_across_completed_scans']} distinct candidate "
               f"read keys, {t['n_unique_observed_partner_keys_across_completed_scans']} with a partner observed at "
               "one or more junctions. These are unions of read group/name keys, not independent path-spanning molecules.")
    st.markdown("**Unique junction scans**")
    scan_frame = _frame(report["scans"])
    for field in ("endpoint_A","endpoint_B"):
        scan_frame[field] = [f"{r[field]['chrom']}:{r[field]['pos1']} {r[field]['side']}" for r in report["scans"]]
    st.dataframe(scan_frame, hide_index=True)
    st.markdown("**Path occurrence results**")
    st.caption("Repeated occurrences and parallel graph records share the scan ID and counts. "
               "Coverage status is separate from candidate support; missing counts are not zeros.")
    occurrence_frame = _frame(report["occurrences"])
    st.dataframe(occurrence_frame, hide_index=True)
    metadata = dict(**provenance, source_bam=report["source_bam"],
                    declared_sample=report["declared_sample"], declared_assembly=report["declared_assembly"])
    for label, frame, name in (("Unique junction scan TSV",scan_frame,"path_unique_junction_scans.tsv"),
                               ("Path occurrence TSV",occurrence_frame,"path_junction_occurrences.tsv")):
        st.download_button(label, frame.assign(**{k:v for k,v in metadata.items() if k not in frame.columns},
                                               scan_settings=json.dumps(report["settings"],sort_keys=True)).to_csv(sep="\t", index=False),
                           name, mime="text/tab-separated-values", key=prefix+name)
    st.download_button("Complete path evidence JSON",json.dumps(report,indent=2),
                       "path_read_evidence.json",mime="application/json",key=prefix+"_download")
    with st.expander("Inspect a completed junction"):
        completed = {r["scan_id"]:r for r in report["scans"] if r["scan_status"] == "Completed"}
        if completed:
            selected = st.selectbox("Completed scan ID", list(completed), key=prefix+"_selected")
            scan = completed[selected]
            result = dict(scan["result"], source_bam=report["source_bam"],
                          declared_sample=report["declared_sample"], declared_assembly=report["declared_assembly"],
                          graph_junction=dict(**metadata, scan_id=selected, occurrence_ids=scan["occurrence_ids"],
                                              graph_lines=scan["graph_lines"]))
            st.dataframe(pd.DataFrame(result["windows"]),hide_index=True)
            st.caption(f"{scan['n_candidate_read_keys']} candidate keys; {scan['n_partner_geometry_observed']} "
                       "observed partner geometries. Counts refer to this unique endpoint pair.")
            if result["support"]:
                st.dataframe(pd.DataFrame(result["support"]),hide_index=True)
                show_read_pair_explorer(result, key_prefix=f"{prefix}_{identity}_{selected}")
        else:
            st.info("No completed scans.")
