"""Native AA, CoRAL and Decoil path viewer and optional selected-path comparison."""
from __future__ import annotations

from collections import defaultdict
from html import escape
import json

import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from genomeloom.amplicon_matching import PROVENANCE
from genomeloom.native_workspace_data import (
    CALLERS, SCOPE, allowed_origins, compare_native_paths, demo_inventory, load_native_files,
    path_inventory_table, path_rows, path_tsv, selected_path, source_details,
)
from genomeloom.reconciliation_workspace_data import candidate_table, candidate_tsv, digest

from genomeloom.visual_style import REVERSE_OUTLINE, PLOT_BACKGROUND
from genomeloom.topology_style import (
    chromosome_palette, occurrence_label, circular_layout as circle_style, linear_layout,
    topology_plot_config, CIRCLE_LABEL_MIN_DEGREES, LINE_LABEL_MIN_FRACTION,
    CIRCLE_RING_BASE, CIRCLE_RING_THICKNESS, CIRCLE_RING_OUTLINE_WIDTH,
)
_COMPARE="native_workspace_comparison"
_MAX_PLOT_FRAGMENTS=2000


def _palette(chromosomes):
    return chromosome_palette(chromosomes)


def make_native_figure(inventory, record_id, *, circular_layout=None, palette=None):
    """Plot all ordered native occurrences with exact, proportional path lengths.

    Reference coordinates in hover remain source coordinates. Normalized
    offsets are used only along the reported traversal, not as an inferred
    genomic axis. Repeated fragment IDs are separate occurrences.
    """
    rows=path_rows(inventory,record_id)
    path=selected_path(inventory,record_id)
    total=path["traversal_length_bp"]
    if len(rows)>_MAX_PLOT_FRAGMENTS:
        raise ValueError("Too many occurrences for the full interactive plot.")
    circular=path["circular"] if circular_layout is None else circular_layout
    if circular and not path["circular"]:
        raise ValueError("A reported linear path cannot use the circular layout.")
    if palette is None:
        palette=_palette(r["chromosome"] for r in rows)
    groups=defaultdict(list)
    for r in rows:
        groups[r["chromosome"],r["strand"]].append(r)
    fig=go.Figure()
    shown=set()
    label_angles,label_texts=[],[]
    for (chrom,strand),items in sorted(groups.items()):
        labels=[f'{r["occurrence"]}: {escape(r["fragment_id"])}{r["strand"]}' for r in items]
        hover=[]
        for r,label in zip(items,labels):
            text=(f'Occurrence {label}<br>Source: {escape(chrom)}:{r["source_start"]:,}–{r["source_end"]:,}'
                  f'<br>Length: {r["length_bp"]:,} bp<br>Traversal: {r["path_start0"]:,}–{r["path_end0"]:,} bp')
            if inventory["declared_caller"]=="Decoil":
                text+=(f'<br>Reported coverage: {escape(r["reported_fragment_coverage"])}'
                       f'<br>Reported proportion: {escape(r["reported_estimated_proportion"])}')
            hover.append(text)
        common=dict(name=escape(chrom),legendgroup=escape(chrom),showlegend=chrom not in shown,
                    marker=dict(color=palette[chrom],
                                line=dict(color=REVERSE_OUTLINE if strand=="-" else PLOT_BACKGROUND,width=CIRCLE_RING_OUTLINE_WIDTH if circular else 1.5)),
                    hovertext=hover,hovertemplate="%{hovertext}<extra></extra>")
        shown.add(chrom)
        if circular:
            angles=[360*(r["path_start0"]+r["length_bp"]/2)/total for r in items]
            widths=[360*r["length_bp"]/total for r in items]
            fig.add_trace(go.Barpolar(r=[CIRCLE_RING_THICKNESS]*len(items),base=[CIRCLE_RING_BASE]*len(items),theta=angles,width=widths,**common))
            for i,width in enumerate(widths):
                if width>=CIRCLE_LABEL_MIN_DEGREES:
                    label_angles.append(angles[i])
                    label_texts.append(occurrence_label(items[i]["occurrence"],strand))
        else:
            fig.add_trace(go.Bar(x=[r["length_bp"] for r in items],
                base=[r["path_start0"] for r in items],y=["Reported path"]*len(items),
                orientation="h",text=[occurrence_label(r["occurrence"],strand)
                                      if r["length_bp"]/total>=LINE_LABEL_MIN_FRACTION else ""
                                      for r in items],textposition="inside",**common))
    if circular:
        if label_texts:
            fig.add_trace(go.Scatterpolar(r=[1.09]*len(label_texts),theta=label_angles,
                text=label_texts,mode="text",textfont=dict(size=12),showlegend=False,hoverinfo="skip"))
        fig.update_layout(**circle_style(total,"reported circle"))
    else:
        fig.update_layout(**linear_layout(total))
    return fig



# Native source snapshots are separate from temporary widget state. Retain
# only bounded display choices when another workspace/section is shown;
# comparison acknowledgment is deliberately not restored.
_NATIVE_CHOICES = "native_workspace_display_choices"


def _remembered_option(widget,label,options,*,key,**kwargs):
    options=list(options)
    memory=dict(st.session_state.get(_NATIVE_CHOICES,{}))
    if key not in st.session_state and memory.get(key) in options:
        st.session_state[key]=memory[key]
    value=widget(label,options,key=key,**kwargs)
    memory.pop(key,None)
    memory[key]=value
    st.session_state[_NATIVE_CHOICES]=dict(list(memory.items())[-32:])
    return value


def _load_panel(side,caller,mode,context):
    store="native_workspace_input_"+side
    current=digest([caller,mode,context])[:16]
    old=st.session_state.get(store)
    if old is not None and old["context"]!=current:
        st.session_state.pop(store,None)
        st.session_state.pop(_COMPARE,None)
        old=None
    if mode=="Invented demonstration":
        return demo_inventory(caller)
    ext="reconstruction BED/TSV" if caller=="Decoil" else "cycles text"
    with st.form("native_workspace_load_"+side+current):
        path=st.text_input(f"Input {side} local {ext} path")
        summary=st.text_input(f"Input {side} optional Decoil summary path") if caller=="Decoil" else ""
        with st.expander("Reference and sample declarations"):
            assembly=st.selectbox(f"Input {side} reference assembly",["Unresolved","GRCh37","GRCh38"])
            sample=st.text_input(f"Input {side} reported sample (optional)")
            origin=st.selectbox(f"Input {side} original coordinate origin",["Unresolved",*allowed_origins(caller)])
            st.caption("Leave origin unresolved if unknown. Native path viewing does not require a declaration.")
            attested=st.checkbox(f"Input {side} coordinate origin is user-attested")
            note=st.text_input(f"Input {side} origin provenance note (required if attested)")
        load=st.form_submit_button(f"Load input {side}",type="primary")
    if load:
        st.session_state.pop(store,None)
        st.session_state.pop(_COMPARE,None)
        try:
            if not path.strip():
                raise ValueError("Provide the native reconstruction file path.")
            if attested and origin=="Unresolved":
                raise ValueError("Select an explicit origin before attesting it.")
            with st.spinner("Reading native reconstruction records…"):
                inv=load_native_files(path.strip(),caller=caller,summary_path=summary.strip() or None,
                        assembly=None if assembly=="Unresolved" else assembly,sample=sample.strip() or None,
                        origin=None if origin=="Unresolved" else origin,
                        origin_status=("Unresolved" if origin=="Unresolved" else
                                       "User-attested origin" if attested else "Exploratory assumption"),
                        evidence_note=note.strip() or None)
            old=dict(context=current,value=inv)
            st.session_state[store]=old
        except (OSError,ValueError,UnicodeError) as exc:
            st.error(f"Cannot load input {side}: {exc}")
            return None
    if old is not None:
        st.caption("Using the last submitted file snapshot. Load again to include changed inputs or declarations.")
        return old["value"]
    return None


def _path_selector(inv,side):
    source=source_details(inv)
    st.caption(f'{source["caller"]} · {source["file"]} · {source["sample"] or "Sample unresolved"} · '
               f'{source["assembly"] or "Assembly unresolved"}')
    coord=source["coordinate_declaration"]
    st.caption(f'Original coordinate origin: {coord["origin"] or "Unresolved"} · {coord["status"]}')
    paths={p["record_id"]:p for p in inv["paths"]}
    if not paths:
        st.info("No paths reported by this input. This does not establish absence of ecDNA.")
        return None
    label="Circular ID" if inv["declared_caller"]=="Decoil" else "Path ID"
    return _remembered_option(st.selectbox,f"Input {side} record",list(paths),format_func=lambda i:
        f'{label} {i} · {paths[i]["reported_topology"]} · {paths[i]["traversal_length_bp"]:,} bp',
        key="native_ws_record_"+side+digest(source)[:18])


def _show_plot(inv,record,side,*,comparison=False,palette=None):
    path=selected_path(inv,record)
    st.markdown(f'**{inv["declared_caller"]} · {record}**')
    a,b=st.columns(2)
    a.metric("Reported traversal length",f'{path["traversal_length_bp"]:,} bp')
    b.metric("Fragment occurrences",path["n_fragment_occurrences"])
    abundance=path["abundance"]
    st.caption(f'{abundance["kind"]}: '+", ".join(abundance["raw_values"]))
    token=digest([source_details(inv),record,comparison])[:18]
    circular=path["circular"] and not comparison
    if path["circular"] and not comparison:
        circular=_remembered_option(st.radio,"Path layout",["Circular","Linear"],horizontal=True,
                          key="native_ws_layout_"+token)=="Circular"
    if path["n_fragment_occurrences"]<=_MAX_PLOT_FRAGMENTS:
        st.plotly_chart(make_native_figure(inv,record,circular_layout=circular,palette=palette),
            use_container_width=True,config=topology_plot_config(),key="native_ws_plot_"+side+token)
    else:
        st.info("Too many occurrences for the full plot; use the complete fragment export.")
    if path["n_fragment_occurrences"]<=_MAX_PLOT_FRAGMENTS:
        st.caption("Occurrence labels show traversal order and orientation; hover for full IDs. Colors indicate chromosomes. "
                   "Dark outlines indicate reverse orientation. The chart camera exports SVG. "
                   + ("Linearized view closes at both ends." if path["circular"] and not circular else
                      "Reported topology only; not a physical molecule."))


def _paged(rows,key):
    if not rows:
        st.info("No records to display.")
        return
    page=1
    last=(len(rows)-1)//150+1
    if last>1:
        page=int(st.number_input("Table page",min_value=1,max_value=last,value=1,step=1,key=key+str(last)))
        st.caption(f"Rows {(page-1)*150+1}–{min(page*150,len(rows))} of {len(rows)}.")
    st.dataframe(pd.DataFrame(rows[(page-1)*150:page*150]),hide_index=True,use_container_width=True)


def _details(inv,record,side):
    token=digest([source_details(inv),record,side])[:18]
    with st.expander("Reported reconstruction inventory"):
        _paged(path_inventory_table(inv),"native_ws_inventory_"+token)
        if inv["declared_caller"]=="Decoil" and inv["source"]["summary_only_ids"]:
            st.caption("Summary-only IDs: "+", ".join(inv["source"]["summary_only_ids"]))
    if record is not None:
        rows=path_rows(inv,record)
        _paged(rows,"native_ws_fragments_"+token)
        st.caption("Source coordinate fields are unchanged. Path offsets are 0-based half-open on the reported traversal. "
                   "Normalized reference coordinates are available only under a declared origin.")
        if inv["declared_caller"]=="Decoil":
            p=selected_path(inv,record)
            meta=p["native_metadata"]
            st.caption(f'Decoil summary: {meta["summary_status"]} · size: {meta["summary_size_status"]} · '
                       f'proportion: {p["abundance"]["summary_consistency_status"]}')
            with st.expander("Native summary and abundance metadata"):
                if meta["summary_matches"]:
                    st.dataframe(pd.DataFrame([x["raw_fields"] for x in meta["summary_matches"]]),hide_index=True)
                else:
                    st.caption("No unique matching summary record is established.")
                st.caption("All matching summary rows are retained; Decoil-reported labels are not new GenomeLoom calls.")
        st.download_button("Download all selected fragment occurrences (TSV)",path_tsv(inv,record),
            "genomeloom_native_fragments.tsv",mime="text/tab-separated-values",key="native_ws_tsv_"+token)
    with st.expander("Source provenance"):
        data=source_details(inv)
        st.json(data,expanded=False)
    st.download_button("Download native inventory (JSON)",json.dumps(inv,indent=2,allow_nan=False),
        "genomeloom_native_inventory.json",mime="application/json",key="native_ws_json_"+token)


def _comparison(a,b,aid,bid,mode):
    if not all(i["declared_assembly"] and i["declared_sample"] and i["coordinate_declaration"]["origin"]
               for i in (a,b)):
        st.session_state.pop(_COMPARE,None)
        st.info("Comparison requires both source sample labels, a compatible reference assembly and explicit "
                "original coordinate origins. Reload inputs with declarations only when they are known "
                "or justified as exploratory assumptions. Native viewing remains available without them.")
        return
    if a["declared_assembly"]!=b["declared_assembly"]:
        st.session_state.pop(_COMPARE,None)
        st.warning("Reference assemblies differ; coordinate comparison is not assessed.")
        return
    st.subheader("Compare selected native paths")
    scope=digest([source_details(a),source_details(b),aid,bid,mode])[:18]
    pairing=st.selectbox("Specimen pairing evidence",list(PROVENANCE),key="native_ws_pairing_"+scope)
    tolerance=int(st.number_input("Junction proximity window (bp)",min_value=0,max_value=10000,value=1,step=1,
                                  key="native_ws_tolerance_"+scope))
    acknowledged=st.checkbox("Acknowledge the displayed coordinate, assembly and specimen assumptions. "
                              "Compare reported geometries only.",key="native_ws_ack_"+scope)
    token=digest([scope,pairing,tolerance,acknowledged])[:20]
    old=st.session_state.get(_COMPARE)
    if old is not None and old["token"]!=token:
        st.session_state.pop(_COMPARE,None)
        old=None
    if st.button("Compare native paths",type="primary",key="native_ws_compare_"+scope):
        st.session_state.pop(_COMPARE,None)
        old=None
        try:
            with st.spinner("Comparing normalized geometry and native junction incidence…"):
                value=compare_native_paths(a,b,record_a=aid,record_b=bid,specimen_pairing=pairing,
                                           confirmed=acknowledged,proximity_bp=tolerance)
            old=dict(token=token,value=value)
            st.session_state[_COMPARE]=old
        except (ValueError,RuntimeError) as exc:
            st.error(f"Cannot compare paths: {exc}")
    if old is None:
        return
    r=old["value"]
    m=r["metrics"]
    if m["exact_normalized_traversal"]:
        st.success("Exact normalized reference traversal")
    else:
        st.info("Different normalized reported traversals")
    st.caption(f'{r["specimen_pairing"]} · '+("Exploratory comparison" if r["exploratory"] else "User-attested declarations")+
               " · No read evidence or biological agreement established.")
    x,y,z=st.columns(3)
    x.metric("Shared unique reference",f'{m["shared_unique_reference_bp"]:,} bp')
    y.metric("Reference overlap (Jaccard)",f'{m["unique_reference_jaccard"]:.1%}')
    z.metric("Multiplicity overlap (Jaccard)",f'{m["multiplicity_jaccard"]:.1%}')
    p=r["query_plan"]["proximity"]["summary"]
    x,y,z=st.columns(3)
    x.metric("Exact oriented pairs",p["exact_oriented_pairs"])
    y.metric("Near oriented pairs",p["near_oriented_pairs"])
    z.metric("Orientation-discordant pairs",p["coordinate_near_orientation_discordant_pairs"])
    if 0<len(r["query_plan"]["proximity"]["pairs"])<=30:
        from genomeloom.reconciliation_workspace_view import _link_figure
        st.plotly_chart(_link_figure(r["query_plan"]),use_container_width=True,
                        config=dict(displaylogo=False),key="native_ws_links_"+token)
    _paged(candidate_table(r["query_plan"]),"native_ws_pairs_"+token)
    st.caption("A/B candidate junction labels use 0-based interbase boundaries and retained sequence sides. "
               "Links are not unique assignments; native abundance is not a matching weight.")
    with st.expander("Exact reference multiplicity and oriented junctions"):
        _paged(r["reference_multiplicity"],"native_ws_coverage_"+token)
        _paged(r["oriented_junctions"],"native_ws_exact_"+token)
    x,y=st.columns(2)
    x.download_button("Download native comparison (JSON)",json.dumps(r,indent=2,allow_nan=False),
                      "genomeloom_native_comparison.json",mime="application/json",key="native_ws_result_"+token)
    y.download_button("Download all candidate pairs (TSV)",candidate_tsv(r["query_plan"]),
                      "genomeloom_native_candidate_pairs.tsv",mime="text/tab-separated-values",key="native_ws_pairs_tsv_"+token)


def show_native_workspace():
    st.header("Native reconstructions")
    st.caption(SCOPE)
    mode=_remembered_option(st.radio,"Native reconstruction inputs",["Invented demonstration","Local reconstruction files"],
                  horizontal=True,key="native_ws_input_mode")
    if mode=="Invented demonstration":
        st.info("Invented AA-compatible and Decoil records with defined coordinates and a split/reversed repeat example. "
                "No real sample or external caller accuracy is represented.")
    task=_remembered_option(st.radio,"Native workspace",["Explore one reconstruction","Compare two reported paths"],
                  horizontal=True,key="native_ws_task")
    caller_a=_remembered_option(st.selectbox,"Input A caller",CALLERS,key="native_ws_caller_A")
    a=_load_panel("A",caller_a,mode,"primary")
    if a is None:
        return
    aid=_path_selector(a,"A")
    if task=="Explore one reconstruction":
        st.session_state.pop(_COMPARE,None)
        if aid is not None:
            _show_plot(a,aid,"A")
        _details(a,aid,"A")
        return
    caller_b=_remembered_option(st.selectbox,"Input B caller",[c for c in CALLERS if c!=caller_a],
                          key="native_ws_caller_B_"+caller_a)
    b=_load_panel("B",caller_b,mode,digest(source_details(a)))
    if b is None:
        return
    bid=_path_selector(b,"B")
    if aid is None or bid is None:
        st.session_state.pop(_COMPARE,None)
        return
    palette=_palette([r["chromosome"] for r in path_rows(a,aid)+path_rows(b,bid)])
    x,y=st.columns(2)
    with x:
        _show_plot(a,aid,"A",comparison=True,palette=palette)
    with y:
        _show_plot(b,bid,"B",comparison=True,palette=palette)
    _comparison(a,b,aid,bid,mode)
    with st.expander("Review individual input fragments"):
        selected=st.radio("Fragment table input",["A","B"],horizontal=True,key="native_ws_fragment_input")
        inv,record=(a,aid) if selected=="A" else (b,bid)
        # Keep this details table separate from source provenance expanders.
        _paged(path_rows(inv,record),"native_ws_compare_fragments_"+digest([source_details(inv),record])[:16])
        st.download_button("Download selected input occurrences (TSV)",path_tsv(inv,record),
            "genomeloom_native_fragments.tsv",mime="text/tab-separated-values",key="native_ws_compare_fragments_tsv")
