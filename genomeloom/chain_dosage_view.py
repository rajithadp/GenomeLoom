"""Opt-in joint depth and ordered-chain compatibility allocation."""
import json

import pandas as pd
import streamlit as st

from genomeloom.chain_dosage import chain_aware_allocation
from genomeloom.relative_dosage import _digest

_SNAPSHOT = "chain_dosage_snapshot"


def show_chain_dosage(report, dosage, token):
    with st.expander("Ordered read-chain and dosage allocation"):
        st.caption("Use observed ordered junction chains to refine the feasible mixtures of explored circular and open architectures. Read-key counts are retained, not converted to copy number.")
        if not report["source_graph"].get("chains"):
            st.info("No ordered constraints were supplied by the graph. Use the depth-only joint model.")
            return
        a,b = st.columns(2)
        depth = a.number_input("Minimum % of maximum depth allocation",90,100,99,key="chain_depth_fraction_"+token)
        chain = b.number_input("Minimum % of maximum common chain fraction for ranges",90,100,99,key="chain_score_fraction_"+token)
        key = (token,_digest(report),_digest(dosage),depth,chain)
        snap = st.session_state.get(_SNAPSHOT)
        if snap and snap["key"] != key:
            st.session_state.pop(_SNAPSHOT,None)
            snap=None
        if st.button("Calculate chain-aware allocation",key="chain_dosage_run_"+token):
            st.session_state.pop(_SNAPSHOT,None)
            snap=None
            try:
                with st.spinner("Replaying ordered compatibility and solving shared depth constraints…"):
                    r=chain_aware_allocation(report,dosage,depth_fraction=depth/100,chain_fraction=chain/100)
                snap=dict(key=key,result=r)
                st.session_state[_SNAPSHOT]=snap
            except ImportError:
                st.error("Install the optional solver with: python -m pip install 'scipy>=1.10'")
            except (ValueError,TypeError,KeyError,RuntimeError) as exc:
                st.error("Chain-aware allocation unavailable: "+str(exc))
        if not snap:
            return
        r=snap["result"];m=r["model"]
        st.warning("The common chain fraction is a conditional mathematical compatibility objective, not the percentage of reads explained, a probability, biological abundance or a physical ecDNA call.")
        if any(r[k]["status"]=="Truncated" for k in ("circular_search","open_search")):
            st.warning("Candidate search is incomplete. All results refer only to explored candidates.")
        if not m["n_multi_transition_chains"]:
            st.warning("All observed constraints contain only one transition. They provide junction support, not evidence for the order of multiple junctions on one read.")
        a,b,c=st.columns(3)
        f=m["maximum_common_ceiling_fraction"]
        a.metric("Maximum common chain fraction",f"{100*f:.2f}%" if f is not None else "Unavailable")
        b.metric("Chains included",f'{m["n_objective_chains"]}/{len(m["chains"])}')
        c.metric("Multi-transition chains",m["n_multi_transition_chains"])
        if m["status"]!="Optimized":
            st.info("No positive-capacity assessed chain objective is available. No chain-conditioned ranges are emitted.")
        else:
            st.caption(f"Depth floor: {depth}% of the depth-only maximum. Candidate ranges retain {chain}% of the common chain optimum. Range endpoints are separate feasible mixtures, not simultaneous counts.")
        st.write("Ordered chain evidence")
        if m["chains"]:
            st.dataframe(pd.DataFrame([
                {"Chain":v["chain_id"],"Read keys":v["n_distinct_read_keys"],"Transitions":v["n_transitions"],
                 "Circular matches":None if v["circular_ids"] is None else len(v["circular_ids"]),
                 "Open matches":None if v["open_ids"] is None else len(v["open_ids"]),
                 "Standalone ceiling":v["standalone_compatible_ceiling"],
                 "Depth-only min":v["depth_only_minimum"],"Depth-only max":v["depth_only_maximum"],
                 "Chain-aware min":v["chain_conditional_minimum"],"Chain-aware max":v["chain_conditional_maximum"],
                 "Status":v["status"]} for v in m["chains"]]),hide_index=True)
        if m["candidate_ranges"]:
            st.write("Conditional candidate coefficient ranges")
            st.dataframe(pd.DataFrame(m["candidate_ranges"]),hide_index=True)
        if m["range_status"]=="Not_computed_group_budget":
            st.info("The distinct candidate profile count exceeds the range budget. The common optimum and chain ranges are available, but candidate ranges were not computed.")
        groups=[g for g in m["example_group_allocation"] if len(g["candidate_ids"])>1]
        if groups:
            st.caption("These groups share both the measured multiplicity and observed chain compatibility profiles; the objective cannot distinguish members.")
            st.dataframe(pd.DataFrame([{"Group":g["group_id"],"Candidates":", ".join(g["candidate_ids"])}
                for g in groups]),hide_index=True)
        st.download_button("Download chain-aware allocation (JSON)",json.dumps(r,indent=2,allow_nan=False),
                           "genomeloom_chain_dosage.json",mime="application/json",key="chain_dosage_download_"+token)
        st.caption(r["scope"])
