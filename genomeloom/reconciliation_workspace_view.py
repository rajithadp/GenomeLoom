"""One group-at-a-time junction comparison and optional dataset evidence UI."""
from __future__ import annotations

from html import escape
import json

import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from genomeloom.junction_evidence import Settings
from genomeloom.junction_reconciliation_evidence import DatasetDeclaration, inspect_junction_datasets
from genomeloom.junction_uncertainty import CLASSES
from genomeloom.reconciliation_workspace_data import (
    SCENARIOS, build_group_snapshot, candidate_links, candidate_table, candidate_tsv,
    digest, group_query_snapshot, junction_label, junction_table,
)

from genomeloom.visual_style import MATCH_COLORS, REVERSE_OUTLINE, PLOT_BACKGROUND, plot_style

_GROUP = "junction_workspace_group"
_QUERY = "junction_workspace_query"
_EVIDENCE = "junction_workspace_evidence"
_PAGE_SIZE = 150
_COLORS = dict(zip(CLASSES, (MATCH_COLORS["exact"], MATCH_COLORS["near"],
                            MATCH_COLORS["orientation_discordant"]), strict=True))
_DASHES = dict(zip(CLASSES, ("solid", "dash", "dot"), strict=True))


def clear_workspace():
    for key in (_GROUP, _QUERY, _EVIDENCE):
        st.session_state.pop(key, None)


def _fmt(value):
    return "Not assessed" if value is None else value


def _paged_rows(rows, *, key):
    if not rows:
        st.info("No records in this selection.")
        return []
    last = (len(rows)-1)//_PAGE_SIZE+1
    page = 1
    if last > 1:
        page = int(st.number_input("Table page", min_value=1, max_value=last, value=1, step=1,
                                   key=key+"_page_"+str(last)))
    shown = rows[(page-1)*_PAGE_SIZE:page*_PAGE_SIZE]
    st.caption(f"Showing {(page-1)*_PAGE_SIZE+1}–{(page-1)*_PAGE_SIZE+len(shown)} of {len(rows)} records.")
    st.dataframe(pd.DataFrame(shown), hide_index=True, use_container_width=True)
    return shown


def _link_figure(plan):
    data = candidate_links(plan)
    pairs = data["pairs"]
    nodes = data["nodes"]
    positions = {}
    for side in ("A","B"):
        count = len(nodes[side])
        for i,r in enumerate(nodes[side]):
            positions[side,r["lineage_id"]] = (0 if side=="A" else 1,
                                             0.5 if count==1 else 1-i/(count-1))
    fig = go.Figure()
    for category in CLASSES:
        x,y=[],[]
        for p in pairs:
            if p["relationship"]==category:
                ax,ay=positions["A",p["A_lineage_id"]]
                bx,by=positions["B",p["B_lineage_id"]]
                x.extend((ax,bx,None))
                y.extend((ay,by,None))
        if x:
            fig.add_trace(go.Scatter(x=x,y=y,mode="lines",name=category,
                line=dict(color=_COLORS[category],width=2,dash=_DASHES[category]),hoverinfo="skip"))
    for side in ("A","B"):
        coords=[positions[side,r["lineage_id"]] for r in nodes[side]]
        if not coords:
            continue
        fig.add_trace(go.Scatter(x=[x for x,y in coords], y=[y for x,y in coords],
            mode="markers+text",showlegend=False,name="Input "+side,
            text=[f'{side} J{r["edge_id"]}' for r in nodes[side]],
            textposition="middle left" if side=="A" else "middle right",
            marker=dict(size=11,color=REVERSE_OUTLINE,line=dict(color=PLOT_BACKGROUND,width=1)),
            customdata=[[escape(junction_label(r)),r["n_occurrences"],r["n_candidates"]]
                        for r in nodes[side]],
            hovertemplate="%{text}<br>%{customdata[0]}<br>Occurrences: %{customdata[1]}"
                          "<br>Candidate partners: %{customdata[2]}<extra></extra>"))
    fig.update_layout(**plot_style(), height=min(780,max(320,34*max(map(len,nodes.values()))+110)),
                      margin=dict(l=50,r=50,t=15,b=30),legend=dict(orientation="h"),
                      xaxis=dict(visible=False,range=[-.23,1.23],fixedrange=True),
                      yaxis=dict(visible=False,range=[-.08,1.08],fixedrange=True))
    return fig


def _occurrence_details(graph, row):
    files={s["source_id"]:s["file"] for s in graph["sources"]}
    edges={e["edge_id"]:e for e in graph["edges"]}
    for side in ("A","B"):
        edge=edges[int(row[side+"_junction"][1:])]
        rows=[dict(source=files[o["source_id"]],path=o["path_key"],
                 from_fragment=o["from_fragment_id"],to_fragment=o["to_fragment_id"],
                 from_occurrence=o["from_occurrence"],to_occurrence=o["to_occurrence"],
                 path_boundary0=o["path_boundary0"],closure=o["circular_closure"])
              for o in edge["occurrences"] if o["side"]==side]
        st.markdown(f"**Input {side} · {len(rows)} reported transition occurrence(s)**")
        if rows:
            st.dataframe(pd.DataFrame(rows[:_PAGE_SIZE]),hide_index=True,use_container_width=True)
            if len(rows)>_PAGE_SIZE:
                st.caption("First 150 occurrences shown; the full inventory is in the JSON export.")


def _render_comparison(query, token):
    group=query["group"]
    graph=group["graph"]
    plan=query["plan"]
    p=plan["proximity"]
    s=p["summary"]
    cols=st.columns(3)
    for col,label,value in zip(cols,("Exact oriented pairs","Near oriented pairs","Orientation-discordant pairs"),
            (s["exact_oriented_pairs"],s["near_oriented_pairs"],s["coordinate_near_orientation_discordant_pairs"])):
        col.metric(label,_fmt(value))
    st.caption(f'{graph["summary"]["n_paths_A"]} reported paths in A · {graph["summary"]["n_paths_B"]} in B. '
               f'{s["n_junction_keys_A"]} distinct A junctions · {s["n_junction_keys_B"]} distinct B junctions. '
               "Candidate links are not assignments.")
    if s["assessment_status"]!="Compared":
        st.info("At least one source side has no reported paths. No cross-caller junction assessment is available.")
    elif s["n_candidate_pairs"]:
        if len(p["pairs"])<=40:
            st.plotly_chart(_link_figure(plan),use_container_width=True,
                            config=dict(displaylogo=False),key="junction_ws_links_"+token)
            st.caption("Lines show every candidate within the declared window; only linked junctions appear in this figure.")
        else:
            st.caption("More than 40 candidate links; inspect the filterable tables below instead.")
    else:
        st.info("No candidate junction pairs within this window. This does not establish biological absence.")
    sen=query["sensitivity"]
    with st.expander("Alternative coordinate-origin comparison"):
        if sen["status"]=="Assessed":
            rows=[]
            for label,field in (("Exact oriented","exact_oriented_pairs"),("Near oriented","near_oriented_pairs"),
                               ("Orientation-discordant","coordinate_near_orientation_discordant_pairs")):
                rows.append(dict(relationship=label,primary=sen["before"][field],alternative_B=sen["after"][field]))
            st.dataframe(pd.DataFrame(rows),hide_index=True,use_container_width=True)
            st.caption(f'Candidate pairs changing exact-agreement status: {_fmt(sen["summary"]["n_exact_agreement_changes"])}. '
                       "Neither origin is preferred by maximizing agreement.")
        else:
            st.info(sen["status"])
    view=st.radio("Junction records",["Candidate pairs","All reported junction keys"],
                  horizontal=True,key="junction_ws_records_"+token)
    if view=="Candidate pairs":
        classes=st.selectbox("Candidate relationship",["All",*CLASSES],key="junction_ws_filter_"+token)
        rows=candidate_table(plan)
        if classes!="All":
            rows=[r for r in rows if r["relationship"]==classes]
        shown=_paged_rows(rows,key="junction_ws_candidates_"+token+"_"+str(classes))
        if shown:
            with st.expander("Inspect source transitions for a candidate"):
                by_id={r["candidate"]:r for r in shown}
                selected=st.selectbox("Candidate",list(by_id),
                    format_func=lambda i:f'A {by_id[i]["A_junction"]} ↔ B {by_id[i]["B_junction"]}',
                    key="junction_ws_candidate_"+token+"_"+digest(list(by_id))[:12])
                _occurrence_details(graph,by_id[selected])
    else:
        rows=junction_table(plan)
        side=st.selectbox("Input",["Both","A","B"],key="junction_ws_keys_side_"+token)
        if side!="Both":
            rows=[r for r in rows if r["input"]==side]
        _paged_rows(rows,key="junction_ws_keys_"+token+side)
    st.caption("Coordinates above are 0-based interbase boundaries; L/R denote retained reference sequence sides, not alignment ends.")
    with st.expander("Selected source files and checksums"):
        st.dataframe(pd.DataFrame(group["graph_inputs"]),hide_index=True,use_container_width=True)
        st.caption("Same-stem cycles/graph pairing is user-attested. The source graph footprint is not a path-consistency check.")


def _scan_table(result):
    rows=[]
    for scan in result["scans"]:
        def endpoint(key):
            e=scan[key]
            return f'{e["chrom"]}:{e["pos1"]} {e["side"]}'
        rows.append(dict(query=f'J{scan["scan_id"]}',endpoint_A=endpoint("endpoint_A"),
                         endpoint_B=endpoint("endpoint_B"),scan_status=scan["scan_status"],
                         coverage_status=scan["coverage_status"],evidence_status=scan["evidence_status"],
                         candidate_read_keys=scan["n_candidate_read_keys"],
                         observed_partner_keys=scan["n_partner_geometry_observed"],error=scan["error"]))
    return rows


def _render_evidence(report, token):
    reports={r["declaration"]["dataset_id"]:r for r in report["dataset_reports"]}
    selected=st.selectbox("Review BAM dataset",list(reports),
                          format_func=lambda x:f'Input {x} · {reports[x]["source_bam"]}',
                          key="junction_ws_evidence_review_"+token+"_"+digest(list(reports))[:12])
    r=reports[selected]
    totals=r["totals"]
    st.caption(f'{r["source_bam"]} · linked input {selected} · {r["declaration"]["sample"]} · '
               f'{r["declaration"]["assembly"]} · scan tolerance {report["settings"]["tolerance"]} bp')
    a,b,c=st.columns(3)
    a.metric("Completed unique queries",f'{totals["n_completed"]}/{totals["n_unique_junctions"]}')
    b.metric("Observed-partner junctions",totals["n_observed_partner_junctions"])
    c.metric("Unique candidate keys in this BAM",totals["n_unique_candidate_keys_across_completed_scans"])
    st.caption("Last submitted dataset inspection. Counts describe read-group/name keys across completed queries in one BAM; no pooling across datasets.")
    _paged_rows(_scan_table(r),key="junction_ws_scans_"+token+selected)
    with st.expander("Candidate query and read-key overlap results"):
        rows=[dict(A_query=f'J{x["A_scan_id"]}' if x["A_scan_id"] is not None else "Unavailable",
                   B_query=f'J{x["B_scan_id"]}' if x["B_scan_id"] is not None else "Unavailable",
                   relationship=x["relationship"],A_status=x["A_scan_status"] or x["A_plan_status"],
                   B_status=x["B_scan_status"] or x["B_plan_status"],
                   A_candidate_keys=x["A_candidate_read_keys"],B_candidate_keys=x["B_candidate_read_keys"],
                   overlap_status=x["overlap_status"],shared_read_keys=x["n_read_keys_in_both_queries"])
              for x in r["candidate_queries"]]
        _paged_rows(rows,key="junction_ws_evidence_pairs_"+token+selected)
        st.caption("Same exact scans are reused. Overlapping read keys in nearby queries are not independent support. Blank counts are unavailable.")
    st.download_button("Download dataset evidence (JSON)",json.dumps(report,indent=2,allow_nan=False),
                       "genomeloom_junction_dataset_evidence.json",mime="application/json",
                       key="junction_ws_evidence_download_"+token)


def _show_evidence(query,token):
    st.subheader("Optional read evidence")
    if query["group"]["invented"]:
        st.info("Invented demonstration: query plan only. No local BAM is associated with these paths.")
        return
    graph=query["group"]["graph"]
    if query["plan"]["summary"]["n_eligible_unique_queries"]==0:
        st.info("No eligible oriented junction queries for BAM inspection.")
        return
    mode=st.radio("BAM datasets to inspect",["None","Input A","Input B","Both inputs"],
                  horizontal=True,key="junction_ws_bam_mode_"+token)
    if mode=="None":
        st.session_state.pop(_EVIDENCE,None)
        return
    sides=("A","B") if mode=="Both inputs" else (mode[-1],)
    for side in sides:
        own={r["scan_id"] for r in query["plan"]["side_junctions"]
             if r["side"]==side and r["scan_id"] is not None}
        st.caption(f"Input {side}: {len(own)} linked-side unique queries; "
                   f'{query["plan"]["summary"]["n_eligible_unique_queries"]} if other-side coordinates are included.')
    evidence_token=token+"_"+mode.replace(" ","_")
    previous=st.session_state.get(_EVIDENCE)
    if previous is not None and previous["token"]!=evidence_token:
        st.session_state.pop(_EVIDENCE,None)
    st.caption("Indexed local unpaired long-read BAMs only. Paired-end data are not supported by this scanner. "
               "The declared linked-side sample is user-attested; other-side queries are coordinate questions in the same BAM.")
    declarations,paths=[],{}
    with st.form("junction_ws_bam_form_"+evidence_token):
        for side in sides:
            info=graph["input_"+side]
            st.markdown(f"**Input {side} · {info['caller']}**")
            st.caption(f'{info["sample"]} · {graph["reference_assembly"]}')
            paths[side]=st.text_input(f"Input {side} indexed BAM path",key="junction_ws_bam_path_"+evidence_token+side)
            note=st.text_input(f"Input {side} dataset provenance note",placeholder="Source accession, library or sample relationship",
                               key="junction_ws_bam_note_"+evidence_token+side)
            other=st.checkbox(f"Also inspect other caller's coordinates in input {side} BAM",
                              key="junction_ws_bam_other_"+evidence_token+side)
            declarations.append(DatasetDeclaration(side,side,info["sample"],graph["reference_assembly"],note,
                                                   include_other_side=other))
        with st.expander("Scan settings"):
            a,b=st.columns(2)
            with a:
                tolerance=st.number_input("BAM endpoint tolerance (bp)",min_value=0,max_value=100000,value=0,step=1)
                window=st.number_input("Fetch window radius (bp)",min_value=0,max_value=100000,value=1000,step=100)
                min_mapq=st.number_input("Minimum MAPQ",min_value=0,max_value=254,value=20)
                budget=st.number_input("Max unique queries per BAM",min_value=1,max_value=500,value=50)
            with b:
                min_aligned=st.number_input("Minimum aligned bases",min_value=1,value=100)
                max_gap=st.number_input("Maximum query gap (bp)",min_value=0,value=200)
                max_overlap=st.number_input("Maximum query overlap (bp)",min_value=0,value=100)
                records=st.number_input("Max records per window",min_value=1,max_value=200000,value=50000)
            st.caption("Scan endpoint tolerance is distinct from the junction proximity window above.")
        acknowledged=st.checkbox("Confirm each BAM belongs to its declared source sample/reference, "
                                 "and accept the displayed coordinate assumptions.")
        run=st.form_submit_button("Inspect junction evidence",type="primary")
    if run:
        st.session_state.pop(_EVIDENCE,None)
        try:
            if not all(p.strip() for p in paths.values()):
                raise ValueError("Provide the local BAM path for each selected dataset.")
            settings=Settings(tolerance=int(tolerance),window=int(window),min_mapq=int(min_mapq),
                              min_aligned_bases=int(min_aligned),max_query_gap=int(max_gap),
                              max_query_overlap=int(max_overlap),max_records_per_window=int(records))
            with st.spinner("Inspecting selected dataset junctions…"):
                result=inspect_junction_datasets(graph,declarations,paths,
                    proximity_bp=query["plan"]["proximity"]["tolerance_bp"],settings=settings,
                    acknowledged=acknowledged,max_unique_queries_per_dataset=int(budget))
            st.session_state[_EVIDENCE]=dict(token=evidence_token,result=result)
        except (OSError,ValueError,RuntimeError,ImportError) as exc:
            st.error(f"Cannot inspect datasets: {exc}")
            return
    saved=st.session_state.get(_EVIDENCE)
    if saved is not None:
        _render_evidence(saved["result"],evidence_token)


def show_reconciliation_workspace(snapshot, *, folders=None, demo=False, generation=0):
    st.header("Junction reconciliation")
    options=[name for name,key in SCENARIOS.items() if snapshot.get(key) is not None]
    source_token=digest([snapshot,folders,demo,generation])[:16]
    scenario=st.radio("Coordinate scenario",options,horizontal=True,key="junction_ws_scenario_"+source_token)
    report=snapshot[SCENARIOS[scenario]]
    st.caption(f'{report["input_A"]["caller"]} · {report["input_A"]["sample"]} (A)  vs  '
               f'{report["input_B"]["caller"]} · {report["input_B"]["sample"]} (B)  · {report["assembly"]}')
    st.caption(f'Original origin A: {report["input_A"]["origin"]} · B: {report["input_B"]["origin"]}')
    st.warning(f'{report["specimen_pairing"]}. Coordinate conventions in this workspace are exploratory. '
               "Reported junction agreement is not a biological match.")
    groups={g["group_id"]:g for g in report["groups"]}
    group_id=st.selectbox("Overlap-connected group",list(groups),
        format_func=lambda i:f'Group {i} · {groups[i]["relationship"]} · '
                            f'{len(groups[i]["A_graphs"])} A / {len(groups[i]["B_graphs"])} B',
        key="junction_ws_group_choice_"+source_token+scenario)
    group=groups[group_id]
    st.text("A: "+"; ".join(group["A_graphs"])+"\nB: "+"; ".join(group["B_graphs"]))
    context=digest([source_token,scenario,group_id])[:20]
    loaded=st.session_state.get(_GROUP)
    if loaded is not None and loaded["context"]!=context:
        clear_workspace()
        loaded=None
    if not group["A_graphs"] or not group["B_graphs"]:
        clear_workspace()
        st.info("Unmatched overlap group. No two-caller junction comparison is assessed.")
        return
    if demo:
        confirmed=True
        submitted=loaded is None
        st.info("Invented AA-compatible cycles for this demonstration, not biological reconstructions.")
    else:
        st.caption("The matching graph files and same-stem cycles files are read from the submitted folders. "
                   "Submit graph matching again to include changed graph inventories.")
        confirmed=st.checkbox("Confirm selected cycles and graph files belong to their displayed source amplicons "
                              "and use the declared coordinate conventions.",
                              key="junction_ws_confirm_"+context)
        if not confirmed and loaded is not None:
            clear_workspace()
            loaded=None
        submitted=st.button("Build junction comparison",type="primary",key="junction_ws_build_"+context)
    if submitted:
        clear_workspace()
        loaded=None
        try:
            with st.spinner("Reading paired cycles and building junction incidence…"):
                value=build_group_snapshot(snapshot,scenario=scenario,group_id=group_id,folders=folders,
                                           demo=demo,confirmed=confirmed)
            loaded=dict(context=context,value=value)
            st.session_state[_GROUP]=loaded
        except (ValueError,OSError,UnicodeError) as exc:
            st.error(f"Cannot build junction comparison: {exc}")
            return
    if loaded is None:
        return
    tolerance=int(st.number_input("Junction proximity window (bp)",min_value=0,max_value=10000,
                                  value=1,step=1,key="junction_ws_proximity_"+context))
    token=digest([context,digest(loaded["value"]),tolerance])[:20]
    previous=st.session_state.get(_QUERY)
    if previous is None or previous["token"]!=token:
        st.session_state.pop(_EVIDENCE,None)
        st.session_state.pop(_QUERY,None)
        try:
            with st.spinner("Comparing all candidate endpoint mappings…"):
                query=group_query_snapshot(loaded["value"],proximity_bp=tolerance)
            previous=dict(token=token,value=query)
            st.session_state[_QUERY]=previous
        except (ValueError,RuntimeError) as exc:
            st.error(f"Cannot compute junction candidates: {exc}")
            return
    query=previous["value"]
    _render_comparison(query,token)
    x,y=st.columns(2)
    x.download_button("Download comparison (JSON)",json.dumps(query,indent=2,allow_nan=False),
                      "genomeloom_junction_reconciliation.json",mime="application/json",
                      key="junction_ws_download_"+token)
    y.download_button("Download all candidate pairs (TSV)",candidate_tsv(query["plan"]),
                      "genomeloom_junction_candidates.tsv",mime="text/tab-separated-values",
                      key="junction_ws_tsv_"+token)
    _show_evidence(query,token)
