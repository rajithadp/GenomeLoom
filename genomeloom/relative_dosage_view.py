"""Opt-in matched primary-depth dosage evidence for automatic analysis."""
import json

import pandas as pd
import streamlit as st

from genomeloom.relative_dosage import measure_relative_dosage

_SNAPSHOT="relative_dosage_snapshot"


def show_relative_dosage(report,token):
    discovery=report["automatic_discovery"]
    with st.expander("Relative dosage evidence"):
        st.caption("Measure segment depth with the same primary-alignment filter as the autosomal discovery baseline. This is not absolute copy number.")
        minimum=st.number_input("Minimum segment length for dosage assessment (bp)",1,100000,1000,step=100,
                                key="relative_dosage_minimum_"+token)
        key=(token,report["graph_sha256"],discovery["snapshot_sha256"],int(minimum))
        snap=st.session_state.get(_SNAPSHOT)
        if snap and snap["key"]!=key:
            st.session_state.pop(_SNAPSHOT,None)
            snap=None
        if st.button("Measure relative dosage",key="relative_dosage_measure_"+token):
            st.session_state.pop(_SNAPSHOT,None)
            snap=None
            try:
                with st.spinner("Counting matched primary-alignment bases in graph segments…"):
                    result=measure_relative_dosage(report,discovery,min_segment_bp=int(minimum))
                snap=dict(key=key,result=result)
                st.session_state[_SNAPSHOT]=snap
            except (ValueError,TypeError,KeyError,OSError,RuntimeError,ImportError) as exc:
                st.error("Cannot measure relative dosage: "+str(exc))
        if not snap:
            return
        r=snap["result"]
        st.metric("Median primary-depth baseline",f'{r["baseline_primary_depth"]:.3f}×')
        if r["normalization_status"]=="Zero_baseline":
            st.warning("The autosomal median is zero; relative dosage cannot be assessed.")
        st.warning("Conditional depth-equivalent ceilings are descriptive model calculations, not measured copy number, abundance estimates or topology calls. No candidates are excluded.")
        st.write("Matched-filter primary segment depth")
        st.dataframe(pd.DataFrame(r["segment_depth"]),hide_index=True)
        st.write("Conditional candidate dosage")
        if r["candidate_dosage"]:
            st.dataframe(pd.DataFrame([dict(candidate=x["candidate_id"],topology=x["topology"],
                length_bp=x["traversal_length_bp"],conditional_relative_ceiling=x["conditional_relative_ceiling"],
                status=x["capacity_status"],limiting_segments=", ".join(x["limiting_segments"]))
                for x in r["candidate_dosage"]]),hide_index=True)
        else:
            st.caption("No eligible graph candidates to assess.")
        if r["circular_search"]["status"]=="Truncated" or r["open_search"]["status"]=="Truncated":
            st.warning("Candidate inventory is partial due to search limits.")
        st.download_button("Download relative dosage evidence (JSON)",json.dumps(r,indent=2,allow_nan=False),
                           "genomeloom_relative_dosage.json",mime="application/json",key="relative_dosage_download_"+token)
        st.caption(r["scope"])
    from genomeloom.joint_dosage_view import show_joint_dosage
    show_joint_dosage(r,token)
    from genomeloom.chain_dosage_view import show_chain_dosage
    show_chain_dosage(report,r,token)
