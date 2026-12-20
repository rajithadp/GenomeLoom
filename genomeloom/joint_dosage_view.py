"""Optional conditional allocation, separate from the reconstruction results."""
import json

import pandas as pd
import streamlit as st

from genomeloom.joint_dosage import joint_depth_allocation
from genomeloom.relative_dosage import _digest

_SNAPSHOT = "joint_dosage_snapshot"


def show_joint_dosage(dosage, token):
    with st.expander("Joint architecture depth allocation"):
        st.caption("Compare circular and open architecture mixtures using the same primary-depth budget. Unallocated signal is retained.")
        percentage = st.number_input("Minimum percentage of the maximum allocated signal for joint ranges",
                                     90, 100, 99, step=1, key="joint_dosage_fraction_" + token)
        key = (token, _digest(dosage), percentage)
        snap = st.session_state.get(_SNAPSHOT)
        if snap and snap["key"] != key:
            st.session_state.pop(_SNAPSHOT, None)
            snap = None
        if st.button("Calculate joint depth allocation", key="joint_dosage_run_" + token):
            st.session_state.pop(_SNAPSHOT, None)
            snap = None
            try:
                with st.spinner("Solving bounded depth allocation and joint coefficient ranges…"):
                    result = joint_depth_allocation(dosage, optimal_fraction=percentage/100)
                snap = dict(key=key, result=result)
                st.session_state[_SNAPSHOT] = snap
            except ImportError:
                st.error("Install the optional solver with: python -m pip install 'scipy>=1.10'")
            except (ValueError, KeyError, TypeError, RuntimeError) as exc:
                st.error("Joint allocation unavailable: " + str(exc))
        if not snap:
            return
        r = snap["result"]
        st.warning("These are conditional depth-equivalent allocations, not biological abundance, absolute copy number or evidence of physical localisation. A higher allocated fraction does not identify ecDNA.")
        if r["unassessed_segments"]:
            st.warning(f"{len(r['unassessed_segments'])} unassessed graph segments are excluded from all scenarios.")
        if any(r[k]["status"] == "Truncated" for k in ("circular_search", "open_search")):
            st.warning("The bounded candidate inventory is incomplete. Allocations apply only to explored candidates.")
        st.write("Shared measured-depth budget")
        st.dataframe(pd.DataFrame([
            {"Model": s["mode"], "Candidates": s["n_candidates"],
             "Assessed candidates": s["n_assessed_candidates"],
             "Distinct assessed profiles": s["n_distinct_assessed_profiles"],
             "Matrix rank": s["numerical_matrix_rank"],
             "Maximum allocated (%)": None if s["maximum_allocated_fraction"] is None
                                  else round(100*s["maximum_allocated_fraction"], 3),
             "Status": s["status"]} for s in r["scenarios"]]), hide_index=True)
        joint = r["scenarios"][-1]
        st.caption(f"Joint ranges allow any nonnegative mixture attaining at least {percentage}% of the maximum joint allocated signal. Each endpoint can come from a different mixture; they cannot be summed.")
        if joint["range_status"] == "Not_computed_group_budget":
            st.info("Too many distinct assessed profiles for bounded range calculation. Scenario maxima remain available; no ranges are inferred.")
        if r["joint_candidate_ranges"]:
            st.dataframe(pd.DataFrame([
                {"Candidate": x["candidate_id"], "Topology": x["topology"], "Assessment": x["assessment_status"],
                 "Profile group": x["group_id"], "Minimum": x["minimum"], "Maximum": x["maximum"],
                 "Single-candidate ceiling": x["single_candidate_ceiling"], "Range status": x["range_status"]}
                for x in r["joint_candidate_ranges"]]), hide_index=True)
        else:
            st.caption("No candidate coefficients to assess.")
        groups = [g for g in joint["example_group_allocation"] if len(g["candidate_ids"]) > 1]
        if groups:
            st.write("Indistinguishable measured profiles")
            st.dataframe(pd.DataFrame([
                {"Profile group": g["group_id"], "Candidates": ", ".join(g["candidate_ids"])}
                for g in groups]), hide_index=True)
            st.caption("Coverage cannot separate members of the same assessed profile group.")
        if st.checkbox("Show one mathematical allocation example (not a unique solution)",
                       key="joint_dosage_example_" + token):
            st.dataframe(pd.DataFrame(joint["example_segment_allocation"]), hide_index=True)
        st.download_button("Download joint depth allocation (JSON)", json.dumps(r, indent=2, allow_nan=False),
                           "genomeloom_joint_dosage.json", mime="application/json",
                           key="joint_dosage_download_" + token)
        st.caption(r["scope"])
