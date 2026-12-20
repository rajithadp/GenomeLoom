"""Opt-in comparison of possible graph topologies, never a physical call."""
import json

import pandas as pd
import streamlit as st

from genomeloom.reconstruction_plot import make_generated_candidate_figure
from genomeloom.topology_competition import compare_topologies
from genomeloom.topology_style import topology_plot_config

_SNAPSHOT="topology_competition_snapshot"


def show_topology_competition(report,token):
    key=token+":"+report["graph_sha256"]
    snap=st.session_state.get(_SNAPSHOT)
    if snap is not None and snap["key"]!=key:
        st.session_state.pop(_SNAPSHOT,None)
        snap=None
    with st.expander("Circular vs open architecture comparison"):
        st.caption("Explore variant-containing walks between exposed graph ports using the same evidence graph and bounds. Exposed ports are not physical DNA ends.")
        if st.button("Compare graph topologies",key="topology_compare_"+token):
            st.session_state.pop(_SNAPSHOT,None)
            snap=None
            try:
                with st.spinner("Exploring bounded open walks…"):
                    result=compare_topologies(report)
                snap=dict(key=key,result=result)
                st.session_state[_SNAPSHOT]=snap
            except (ValueError,TypeError,KeyError,RuntimeError) as exc:
                st.error("Cannot compare graph topologies: "+str(exc))
        if snap is None:
            return
        r=snap["result"]
        a,b,c=st.columns(3)
        a.metric("Circular graph candidates",r["n_circular_candidates"])
        b.metric("Open graph candidates",r["n_open_candidates"])
        c.metric("Circles embedded in an open walk",sum(x["n_full_lap_open"]>0 for x in r["circular_comparison"]))
        st.warning("Physical localisation not assessed. An open walk can explain a circular traversal without establishing an HSR. Missing open alternatives do not establish ecDNA.")
        if not r["both_searches_complete_within_bounds"]:
            st.warning("At least one search is truncated; inventories are partial.")
        else:
            st.caption("Both searches completed within the declared bounds. Open paths require extra occurrences for the repeated start and any flanks.")
        if r["circular_comparison"]:
            st.dataframe(pd.DataFrame([
                dict(circular_candidate=x["circular_id"],length_bp=x["traversal_length_bp"],
                     full_lap_open_walks=x["n_full_lap_open"],
                     open_walks_with_all_variant_types=x["n_all_variant_types_open"],
                     minimum_open_occurrences=x["minimum_open_occurrences_for_full_lap"],
                     full_lap_fits_necessary_bounds=x["full_lap_not_excluded_by_fragment_and_repeat_bounds"],
                     status=x["status"]) for x in r["circular_comparison"]]),hide_index=True)
        if r["open_candidates"]:
            ps={p["id"]:p for p in r["open_candidates"]}
            pid=st.selectbox("Explore open graph candidate",list(ps),format_func=lambda k:
                f'{k} · {ps[k]["traversal_length_bp"]:,} bp · {ps[k]["fragment_occurrences"]} fragments',
                key="topology_open_candidate_"+token)
            p=ps[pid]
            fig=make_generated_candidate_figure(p,circular=False)
            st.plotly_chart(fig,use_container_width=True,config=topology_plot_config(),
                            key="topology_open_plot_"+token)
            st.caption("Modeled open traversal; not a verified chromosomal molecule.")
            st.write("Full-lap circular embeddings")
            if p["embedded_circular_ids"]:
                st.write(", ".join(p["embedded_circular_ids"]))
            else:
                st.caption("None in the explored circular set.")
            if st.checkbox("Show open walk fragments and bounds",key="topology_open_details_"+token):
                st.dataframe(pd.DataFrame(p["fragments"]),hide_index=True)
                st.json({"start_port":p["start_port"],"end_port":p["end_port"],
                         "capacity":p["capacity"]})
        else:
            st.info("No open walk met these bounds and exposed-port criteria. This result cannot identify physical ecDNA.")
        st.write("Ordered-chain compatibility")
        st.caption("Counts are compatible graph constraints, not independent reads assigned to a topology.")
        if r["chain_comparison"]["assignments"]:
            st.dataframe(pd.DataFrame(r["chain_comparison"]["assignments"]),hide_index=True)
        else:
            st.caption("No supplied chains.")
        st.download_button("Download topology comparison (JSON)",
                           json.dumps(r,indent=2,allow_nan=False),
                           "genomeloom_topology_comparison.json",mime="application/json",
                           key="topology_comparison_download_"+token)
        st.caption(r["scope"])
