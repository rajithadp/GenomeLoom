"""Amplicon Explorer: compare whole graph inventories before path reconciliation."""
from __future__ import annotations

from html import escape
from pathlib import Path
import json

import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from genomeloom.amplicon_matching import (
    ASSEMBLIES, ORIGINS, PROVENANCE, SCOPE, load_graph_directory,
)
from genomeloom.amplicon_matching_view_data import (
    METRICS, demo_snapshot, group_table, matching_snapshot, matrix_data, pair_table, pair_tsv,
)

_SNAPSHOT = "amplicon_matching_snapshot"


def _matrix(report, metric):
    data = matrix_data(report, metric)
    # Plotly hover content can render markup; filenames are untrusted input.
    for row in data["customdata"]:
        for cell in row:
            cell[0], cell[1] = escape(cell[0]), escape(cell[1])
    fig = go.Figure(go.Heatmap(
        x=[escape(v) for v in data["x"]], y=[escape(v) for v in data["y"]],
        z=data["z"], customdata=data["customdata"], zmin=0, zmax=1,
        colorscale=[[0, "#eff2f4"], [.45, "#9abac1"], [1, "#146b70"]],
        colorbar=dict(tickformat=".0%"), xgap=1, ygap=1,
        hovertemplate=("A: %{customdata[0]}<br>B: %{customdata[1]}"
                       "<br>Shared bases: %{customdata[2]:,}"
                       "<br>A coverage: %{customdata[3]:.2%}"
                       "<br>B coverage: %{customdata[4]:.2%}"
                       "<br>Jaccard: %{customdata[5]:.2%}<extra></extra>")
    ))
    fig.update_layout(height=min(800,max(360,120+34*len(data["y"]))),
        margin=dict(l=40,r=30,t=18,b=55), paper_bgcolor="#ffffff",
        plot_bgcolor="#ffffff",font=dict(color="#263746"),
        xaxis=dict(title="Input B",type="category",automargin=True),
        yaxis=dict(title="Input A",type="category",autorange="reversed",automargin=True))
    return fig


def _settings(column, side, caller):
    with column:
        st.markdown(f"**Input {side}**")
        directory = st.text_input(f"Graph folder {side}", key=f"match_folder_{side}",
            help="A local folder containing only the selected *_graph.txt inventory. Nonrecursive.")
        caller = st.text_input(f"Caller {side}",value=caller,key=f"match_caller_{side}")
        sample = st.text_input(f"Reported sample {side}",key=f"match_sample_{side}")
        assembly = st.selectbox(f"Reference assembly {side}",list(ASSEMBLIES[:2]),
                               index=None,key=f"match_assembly_{side}")
        origin = st.selectbox(f"Original coordinate origin {side}",list(ORIGINS),
                             index=None,key=f"match_origin_{side}")
    return directory,caller,sample,assembly,origin


def _render(snapshot):
    primary = snapshot["primary"]
    a,b = primary["input_A"],primary["input_B"]
    st.caption(f'{a["caller"]} · {a["sample"]}  vs  {b["caller"]} · {b["sample"]}'
               f'  ·  {primary["assembly"]}')
    st.caption(f'Original origin A: {a["origin"]} · B: {b["origin"]} · {primary["origin_status"]}')
    if primary["specimen_pairing"] == PROVENANCE[0]:
        st.warning("Specimen pairing is unverified. Shared coordinates do not establish matched biological samples.")
    else:
        st.info("Same-specimen pairing is user-attested, not independently established by GenomeLoom.")
    if not primary["origin_confirmed"]:
        st.warning("Coordinate origins are exploratory assumptions, not verified source conventions.")
    m = primary["summary"]
    cols = st.columns(4)
    for col,label,value in zip(cols,("Input A graphs","Input B graphs","Compared pairs","Positive overlap links"),
                               (m["n_A"],m["n_B"],m["n_pairs"],m["n_positive_links"])):
        col.metric(label,value)
    sens = snapshot["sensitivity"]
    if sens["status"]=="Assessed":
        with st.expander("Coordinate-origin sensitivity", expanded=True):
            cols=st.columns(3)
            cols[0].metric("Positive links (primary / alternate)",
                           f'{sens["primary_positive_links"]} / {sens["alternate_positive_links"]}')
            cols[1].metric("Group membership", "Identical" if sens["groups_identical"] else "Different")
            cols[2].metric("Max shared span difference (bp)",sens["maximum_shared_bp_difference"])
            st.caption(f'Alternative input B origin: {sens["alternate_origin_B"]}. '
                       + ("Positive links identical." if sens["positive_links_identical"]
                          else "Positive links changed; review added and removed links in the JSON report.")
                       + " Sensitivity does not verify the actual coordinate origin.")
    elif sens["status"]=="Not assessed":
        st.warning(f'Alternative B origin could not be assessed: {sens["reason"]}')
    report = primary
    if snapshot["alternate"] is not None:
        selected = st.radio("Display origin scenario",["Primary","Alternative B origin"],
                           horizontal=True,key="match_scenario")
        if selected=="Alternative B origin":
            report=snapshot["alternate"]
            st.caption(f'Displaying alternative B origin: {report["input_B"]["origin"]} (exploratory).')
    metric=st.selectbox("Matrix metric",list(METRICS),key="match_metric")
    st.plotly_chart(_matrix(report,metric),use_container_width=True,
                    config=dict(displaylogo=False,scrollZoom=True),key="matching_matrix")
    st.subheader("Overlap-connected groups")
    st.caption("Any positive shared span creates a link. Connected components may include indirect links "
               "and do not constitute unique assignments or biological amplicon identities.")
    st.dataframe(pd.DataFrame(group_table(report)),hide_index=True,use_container_width=True)
    st.subheader("Pair comparisons")
    positive_only=st.checkbox("Show positive overlap only",value=True,key="match_positive")
    rows=pair_table(report,positive_only=positive_only)
    if rows:
        frame=pd.DataFrame(rows)
        st.dataframe(frame,hide_index=True,use_container_width=True,
            column_config={c:st.column_config.NumberColumn(format="%.4f")
                           for c in ("A_coverage","B_coverage","jaccard")})
        st.caption("Coverage and Jaccard are fractions from 0 to 1. Sorting is descriptive, not an assignment.")
    else:
        st.info("No positive-overlap pairs in the supplied graph inventories.")
    with st.expander("Graph inventory and source checksums"):
        for side in ("A","B"):
            st.markdown(f"**Input {side}**")
            frame=pd.DataFrame([{k:v for k,v in r.items() if k!="intervals0"}
                                for r in report[f"input_{side}"]["graphs"]])
            st.dataframe(frame,hide_index=True,use_container_width=True)
    ca,cb=st.columns(2)
    ca.download_button("Download matching snapshot (JSON)",json.dumps(snapshot,indent=2,allow_nan=False),
                       "genomeloom_amplicon_matching.json",mime="application/json",key="match_json")
    cb.download_button("Download displayed scenario pairs (TSV)",pair_tsv(report),
                       "genomeloom_amplicon_matching_pairs.tsv",mime="text/tab-separated-values",key="match_tsv")


def _show_results(snapshot, *, folders=None, demo=False, generation=0):
    task=st.radio("Cross-caller workspace",["Amplicon matching","Junction reconciliation"],
                  horizontal=True,key="match_workspace_task")
    if task=="Amplicon matching":
        _render(snapshot)
    else:
        from genomeloom.reconciliation_workspace_view import show_reconciliation_workspace
        show_reconciliation_workspace(snapshot,folders=folders,demo=demo,generation=generation)


def show_amplicon_matching():
    st.header("Cross-caller amplicon matching")
    st.caption(SCOPE)
    mode=st.radio("Matching inputs",["Synthetic demonstration","Local graph folders"],
                  horizontal=True,key="match_mode")
    if mode=="Synthetic demonstration":
        st.info("Invented data show a many-to-one group, one-to-one group and unmatched records.")
        _show_results(demo_snapshot(),demo=True)
        return
    with st.form("matching_input_form"):
        ca,cb=st.columns(2)
        a=_settings(ca,"A","AmpliconArchitect")
        b=_settings(cb,"B","CoRAL")
        provenance=st.selectbox("Specimen pairing evidence",list(PROVENANCE),key="match_provenance")
        verified=st.checkbox("Both original coordinate conventions are independently confirmed",
                             key="match_origin_verified")
        alternate=st.checkbox("Assess alternative inclusive origin for input B",value=True,key="match_alternate")
        confirmed=st.checkbox("I have checked the declared assemblies and understand that this is a coordinate-overlap comparison",
                              key="match_confirm")
        submitted=st.form_submit_button("Compare graph inventories",type="primary")
    if submitted:
        st.session_state.pop(_SNAPSHOT,None)
        st.session_state.pop("match_submitted_folders",None)
        from genomeloom.reconciliation_workspace_view import clear_workspace
        clear_workspace()
        st.session_state.pop("match_scenario",None)
        try:
            if not confirmed or not all(a) or not all(b):
                raise ValueError("Complete both graph folders, caller/sample labels, assembly and origin declarations, and acknowledge scope.")
            folders={"A":str(Path(a[0]).expanduser().resolve()),
                     "B":str(Path(b[0]).expanduser().resolve())}
            with st.spinner("Comparing all graph footprint pairs…"):
                ga,gb=load_graph_directory(folders["A"]),load_graph_directory(folders["B"])
                snapshot=matching_snapshot(ga,gb,caller_a=a[1],caller_b=b[1],
                    sample_a=a[2],sample_b=b[2],assembly_a=a[3],assembly_b=b[3],
                    origin_a=a[4],origin_b=b[4],provenance=provenance,
                    origin_confirmed=verified,confirmed=confirmed,compare_alternate=alternate)
            st.session_state[_SNAPSHOT]=snapshot
            st.session_state["match_submitted_folders"]=folders
            st.session_state["match_generation"]=st.session_state.get("match_generation",0)+1
        except (OSError,ValueError,UnicodeError) as exc:
            st.error(f"Cannot compare graph inventories: {exc}")
            return
    snapshot=st.session_state.get(_SNAPSHOT)
    if snapshot is not None:
        st.caption("Results reflect the last successful submitted comparison. Submit again to include folder or form changes.")
        _show_results(snapshot,folders=st.session_state.get("match_submitted_folders"),
                      generation=st.session_state.get("match_generation",0))
