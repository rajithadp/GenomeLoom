"""Whole-inventory reconciliation UI using the established pairwise inspector."""
from __future__ import annotations

import hashlib
import json

import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from genomeloom.architecture_compare import build_comparison
from genomeloom.architecture_reconcile import build_reconciliation, RECONCILIATION_SCOPE
from genomeloom.architecture_view import DEMO_A, DEMO_B, _external, _detail
from genomeloom.path_annotations import ORIGINS

DEMO_INVENTORY_A=DEMO_A+"""Segment 3 chr1 10 29
Cycle=2;Copy_count=4;Segments=3+
Cycle=3;Copy_count=1;Segments=2+,1-
"""
DEMO_INVENTORY_B=DEMO_B+"""Segment 11 chr2 11 30
Cycle=3;Copy_count=9;Segments=9-,8-,10+
Cycle=4;Copy_count=2;Segments=11+
"""
METRICS={
    "Exact normalized traversal":"exact_normalized_traversal",
    "Unique reference Jaccard":"unique_reference_jaccard",
    "Traversal multiplicity Jaccard":"multiplicity_jaccard",
    "Oriented junction Jaccard":"junction_set_jaccard",
}


def matrix_figure(report,metric):
    field=METRICS[metric]
    a=[p["path_id"] for p in report["paths_A"]]
    b=[p["path_id"] for p in report["paths_B"]]
    pairs={(r["A_path_id"],r["B_path_id"]):r for r in report["pairs"]}
    z=[[pairs[i,j][field] for j in b] for i in a]
    if field=="exact_normalized_traversal":
        z=[[int(v) for v in row] for row in z]
        colors=[[0,"#eef1f3"],[.4999,"#eef1f3"],[.5,"#277b72"],[1,"#277b72"]]
        colorbar=dict(tickvals=[0,1],ticktext=["Different","Exact"])
        hov="Exact match: %{z}<br>"
    else:
        colors=[[0,"#f1f3f5"],[.5,"#8cb9c1"],[1,"#145b69"]]
        colorbar=dict(tickvals=[0,.25,.5,.75,1],tickformat=".0%")
        hov="Overlap: %{z:.1%}<br>"
    fig=go.Figure(go.Heatmap(z=z,x=[f"B {j}" for j in b],y=[f"A {i}" for i in a],
                             zmin=0,zmax=1,colorscale=colors,colorbar=colorbar,
                             customdata=[[pairs[i,j]["relationship"] for j in b] for i in a],
                             hovertemplate="%{y} vs %{x}<br>"+hov+"%{customdata}<extra></extra>",
                             hoverongaps=False,xgap=1 if len(b)<=100 else 0,ygap=1 if len(a)<=100 else 0))
    fig.update_layout(height=min(760,max(360,120+30*len(a))),margin=dict(l=30,r=30,t=25,b=45),
                      xaxis=dict(title="Input B: path ID",type="category",side="bottom"),
                      yaxis=dict(title="Input A: path ID",type="category",autorange="reversed"),
                      paper_bgcolor="#ffffff",plot_bgcolor="#ffffff",font=dict(color="#263746"))
    return fig


def _table(rows,columns,*,list_columns=()):
    if not rows:
        st.caption("No reported rows.")
        return
    frame=pd.DataFrame(rows).reindex(columns=columns)
    for k in list_columns:
        frame[k]=frame[k].map(lambda v:", ".join(map(str,v)))
    st.dataframe(frame,hide_index=True,use_container_width=True)


def _identity(a,b):
    # File content and all declarations bind the confirmation and session snapshot.
    return hashlib.sha256(json.dumps([
        dict({k:v for k,v in x.items() if k!="text"},
             decoded_text_sha256=hashlib.sha256(x["text"].encode("utf-8")).hexdigest())
        for x in (a,b)
    ],sort_keys=True).encode()).hexdigest()


def _args(a,b):
    return dict(caller_a=a["caller"],caller_b=b["caller"],file_a=a["file"],file_b=b["file"],
                origin_a=a["origin"],origin_b=b["origin"],assembly_a=a["assembly"],assembly_b=b["assembly"],
                sample_a=a["sample"],sample_b=b["sample"],confirmed=True,
                raw_sha256_a=a["raw_sha256"],raw_sha256_b=b["raw_sha256"])


def _render(report,a,b,selected_path_id,identity):
    m=report["summary"]
    if report["identical_decoded_input_text"]:
        st.info("Identical decoded input texts. This includes self-comparisons when declarations match; it is not independent caller evidence.")
    if m["assessment_status"]!="Compared":
        st.info("At least one input reports no paths. No cross-input path pairs can be assessed.")
    cols=st.columns(4)
    for col,label,value in zip(cols,("Input A paths","Input B paths","Compared pairs","Shared exact classes"),
                              (m["n_paths_A"],m["n_paths_B"],m["n_pairs"],m["n_shared_exact_classes"] if m["n_pairs"] else "Not assessed")):
        col.metric(label,value)
    cols=st.columns(3)
    for col,label,value in zip(cols,("One-to-one exact classes","Non-unique exact classes","Paths with exact counterpart (A / B)"),
                              (m["n_one_to_one_exact_classes"],m["n_nonunique_exact_classes"],
                               f'{m["n_A_paths_with_exact_counterpart"]} / {m["n_B_paths_with_exact_counterpart"]}'
                               if m["n_pairs"] else "Not assessed")):
        col.metric(label,value if m["n_pairs"] else "Not assessed")
    st.caption("A one-to-one class has exactly one reported path record on each side. Non-unique classes retain "
               "all members without assigning partners. Counts of records do not represent molecule counts.")
    if m["n_pairs"]:
        st.caption("Exact class sets: "+("identical" if m["exact_class_set_equal"] else "different")+
                   " · exact class record multiplicities: "+("identical" if m["exact_class_record_multiset_equal"] else "different"))
        metric=st.selectbox("Comparison matrix metric",list(METRICS),key="reconcile_matrix_metric")
        st.plotly_chart(matrix_figure(report,metric),use_container_width=True,config=dict(displaylogo=False,scrollZoom=True),
                        key="reconciliation_matrix")
        st.caption("Matrix order follows path IDs, not a ranking. Blank cells in the junction-overlap matrix "
                   "indicate no oriented junctions in either path (undefined Jaccard).")
    st.markdown("**Exact architecture classes**")
    _table(report["exact_classes"],["group_id","topology","status","A_records","B_records","A_path_ids","B_path_ids"],
           list_columns=("A_path_ids","B_path_ids"))
    with st.expander("Input path inventories and candidate counts"):
        for side in ("A","B"):
            st.markdown(f"**Input {side}**")
            rows=[dict(r,**r["relationship_counts"]) for r in report[f"paths_{side}"]]
            _table(rows,["path_id","group_id","topology","length_bp","reported_copy_count","status","exact_candidate_ids",
                         *report["summary"]["pair_relationship_counts"]],list_columns=("exact_candidate_ids",))
    with st.expander("Complete pair comparison table"):
        _table(report["pairs"],["A_path_id","B_path_id","relationship","same_reported_topology",
              "unique_reference_jaccard","multiplicity_jaccard","junction_set_jaccard",
              "shared_unique_reference_bp","shared_multiplicity_bp","shared_unique_junctions","shared_junction_occurrences"])
    st.download_button("Download all-path reconciliation (JSON)",json.dumps(report,indent=2,allow_nan=False),
                       "genomeloom_architecture_reconciliation.json",mime="application/json",key="reconcile_download")
    if m["n_pairs"] and st.checkbox("Inspect an individual pair",key="reconcile_inspect"):
        ids_a=[p["path_id"] for p in report["paths_A"]]
        ids_b=[p["path_id"] for p in report["paths_B"]]
        ca,cb=st.columns(2)
        aid=ca.selectbox("Inspect path A",ids_a,index=ids_a.index(selected_path_id) if selected_path_id in ids_a else 0,
                         key="reconcile_A_"+identity)
        bid=cb.selectbox("Inspect path B",ids_b,key="reconcile_B_"+identity)
        detail=build_comparison(a["text"],b["text"],path_a_id=aid,path_b_id=bid,**_args(a,b))
        row=next(r for r in report["pairs"] if r["A_path_id"]==aid and r["B_path_id"]==bid)
        if any(row[k]!=v for k,v in detail["metrics"].items()):
            raise ValueError("Selected pair differs from reconciliation matrix.")
        _detail(detail)


def show_reconciliation(project=None,selected_path_id=None):
    st.caption(RECONCILIATION_SCOPE)
    try:
        if project:
            a=dict(text=project["cycles_text"],file=project["cycles_name"],caller="AA-compatible (loaded project)",
                   origin=project["origin"],assembly=project["assembly"],sample=project["sample"],
                   raw_sha256=project["cycles_sha256"])
            if a["origin"] not in ORIGINS:
                st.warning("An original coordinate origin is required. Clear and reload the project with a declared origin.")
                return
            st.caption(f"Input A uses every path in {a['file']} · {a['sample']} · {a['assembly']}")
            mode=st.radio("Comparison inventory B",["This project (self-comparison)","External compatible cycles file"],
                          key="reconcile_project_mode",horizontal=True)
            confirmed=mode=="This project (self-comparison)"
            b=a.copy() if confirmed else _external("B")
        else:
            demo=st.radio("Reconciliation inputs",["Synthetic demonstration","Two external compatible cycles files"],
                          key="reconcile_input_mode",horizontal=True)=="Synthetic demonstration"
            if demo:
                common=dict(caller="Invented",assembly="Synthetic",sample="Invented comparison",raw_sha256=None)
                a=dict(common,text=DEMO_INVENTORY_A,file="invented_inventory_A.txt",origin=ORIGINS[0])
                b=dict(common,text=DEMO_INVENTORY_B,file="invented_inventory_B.txt",origin=ORIGINS[1])
                st.info("Invented inventories include repeated equivalent records, a different traversal with reference overlap, "
                        "and distinct reference regions. No biological data are used.")
            else:
                a=_external("A")
                b=_external("B")
            confirmed=demo
        if a is None or b is None:
            return
        if any(not x[k] for x in (a,b) for k in ("caller","assembly","origin","sample")):
            st.info("Complete both sample, caller, assembly and original coordinate declarations.")
            return
        identity=_identity(a,b)
        if not confirmed:
            confirmed=st.checkbox("Confirm both inventories come from the same sample and reference assembly, with the declared original coordinate conventions",
                                  key="reconcile_confirm_"+identity)
            if not confirmed:
                return
        snapshot=st.session_state.get("architecture_reconciliation_snapshot")
        if not snapshot or snapshot["identity"]!=identity:
            st.session_state.pop("architecture_reconciliation_snapshot",None)
            with st.spinner("Comparing all reported path pairs…"):
                report=build_reconciliation(a["text"],b["text"],**_args(a,b))
            snapshot=dict(identity=identity,report=report)
            st.session_state["architecture_reconciliation_snapshot"]=snapshot
        _render(snapshot["report"],a,b,selected_path_id,identity)
    except (OSError,ValueError,UnicodeError) as exc:
        st.error(f"Cannot reconcile reported architectures: {exc}")
