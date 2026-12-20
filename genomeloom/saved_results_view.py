"""Offline inspection of candidate reports without local sequencing inputs."""
import pandas as pd
import streamlit as st

from genomeloom.saved_results import MAX_UPLOAD_BYTES, list_reports, load_report, selection_token
from genomeloom.reconstruction_view import _results

_SNAPSHOT = "saved_genomeloom_result"


def _show_report(report, token):
    graph = report["source_graph"]
    st.subheader(f'{graph["sample"]} · {graph["assembly"]}')
    st.success("Saved candidate graph replay passed.")
    st.caption("The stored graph, candidate inventory, search bounds and ordered-chain compatibility "
               "replay exactly. Neither the original BAM nor biological localisation was checked.")
    if "bam_evidence" in report:
        ev = report["bam_evidence"]
        tolerance = ev["settings"].get("breakpoint_tolerance_bp", 0)
        st.caption(f"Saved breakpoint tolerance: {tolerance} bp · "
                   f"{len(ev['regions'])} regions · 0-based half-open coordinates")
        with st.expander("Saved regional evidence"):
            st.caption("Reported read-key counts and matched alignment depth are saved observations, "
                       "not newly verified measurements. Depth is not absolute copy number.")
            st.write("Declared regions")
            st.dataframe(pd.DataFrame(ev["regions"]), hide_index=True)
            st.write("Segment alignment depth")
            st.dataframe(pd.DataFrame([
                {k: row[k] for k in ("segment_id", "chrom", "start0", "end0",
                                     "mean_matched_alignment_depth", "n_distinct_read_keys")}
                for row in ev["segment_depth"]]), hide_index=True)
            st.write("Accepted junctions")
            if ev["junction_evidence"]:
                st.dataframe(pd.DataFrame([
                    dict(junction_id=row["junction_id"], kind=row["kind"],
                         boundary_a=":".join(map(str, row["boundary_a"])),
                         boundary_b=":".join(map(str, row["boundary_b"])),
                         distinct_read_keys=row["n_distinct_read_keys"])
                    for row in ev["junction_evidence"]]), hide_index=True)
            else:
                st.caption("No accepted junctions.")
            st.write("Ordered chains")
            if ev["chain_evidence"]:
                st.dataframe(pd.DataFrame([
                    dict(chain_id=row["chain_id"], n_transitions=row["n_transitions"],
                         distinct_read_keys=row["n_distinct_read_keys"])
                    for row in ev["chain_evidence"]]), hide_index=True)
            else:
                st.caption("No ordered chains.")
        st.caption("Live BAM evidence, relative dosage measurement and depth discovery are not rerun in this view.")
    _results(report, "saved_" + token)


def show_saved_results():
    st.subheader("Open saved GenomeLoom results")
    st.caption("Open a candidate report from a previous GenomeLoom analysis or a Kaggle validation ZIP. "
               "No BAM, index, reference FASTA or local analysis permission is required.")
    upload = st.file_uploader("Saved candidate report (JSON or ZIP)", type=["json", "zip"],
                              key="saved_genomeloom_upload",
                              help="Upload a candidate report, not a FASTQ, BAM, or discovery-only file. "
                                   "Maximum upload 64 MiB; maximum selected JSON 32 MiB.")
    if upload is None:
        st.session_state.pop(_SNAPSHOT, None)
        return
    try:
        if upload.size > MAX_UPLOAD_BYTES:
            raise ValueError("Upload exceeds 64 MiB.")
        raw = upload.getvalue()
        members = list_reports(raw, is_zip=upload.name.lower().endswith(".zip"))
        member = (st.selectbox("Saved reconstruction scenario", members,
                               key="saved_genomeloom_member_" + selection_token(raw, None))
                  if members != [None] else None)
        token = selection_token(raw, member)
    except ValueError as exc:
        st.session_state.pop(_SNAPSHOT, None)
        st.error(f"Cannot open saved results: {exc}")
        return
    if st.session_state.get(_SNAPSHOT, {}).get("token") != token:
        st.session_state.pop(_SNAPSHOT, None)
    if st.button("Open saved results", type="primary", key="saved_genomeloom_open"):
        st.session_state.pop(_SNAPSHOT, None)
        try:
            with st.spinner("Checking saved report and replaying the bounded graph…"):
                report = load_report(raw, member)
            st.session_state[_SNAPSHOT] = dict(token=token, report=report)
        except ValueError as exc:
            st.error(f"Cannot open saved results: {exc}")
    snapshot = st.session_state.get(_SNAPSHOT)
    if snapshot and snapshot["token"] == token:
        _show_report(snapshot["report"], token)
