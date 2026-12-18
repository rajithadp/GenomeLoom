"""Interactive presentation/export of the same integrated report snapshot."""
from __future__ import annotations

import json
import pandas as pd
import streamlit as st

from genomeloom.multilayer_data import build_multilayer_data, LAYERS, SCOPE
from genomeloom.multilayer_plot import make_multilayer_figure
from genomeloom.multilayer_circular_plot import make_circular_multilayer_figure
from genomeloom.multilayer_inspection import fragment_inspection, CN_LAYER
from genomeloom.publication_figure import (
    PROFILES, prepare_publication_figure, build_figure_package,
)


def _junction_table(junctions):
    return [dict(occurrence_id=r["occurrence_id"],check_type=r["check_type"],
                 vertex_a=r["vertex_a"],vertex_b=r["vertex_b"],
                 path_boundaries_bp="; ".join(map(str,r["path_positions0"])),
                 graph_status=r["status"],read_status=r["read_display_status"],
                 scan_id=r["scan_id"],candidate_read_keys=r["n_candidate_read_keys"],
                 partner_observed=r["n_partner_geometry_observed"],SA_only=r["n_SA_only"],
                 coverage_status=r["coverage_status"]) for r in junctions]


def _show_fragment(data, order):
    item=fragment_inspection(data,order)
    f,c=item["fragment"],item["fragment_check"]
    st.subheader(f'Occurrence {order} · S{f["segment_id"]}{f["orientation"]}')
    st.caption(f'{f["chrom"]}:{f["source_start"]:,}–{f["source_end"]:,} (raw inclusive) · '
               f'Path [{f["path_start0"]:,}, {f["path_end0"]:,})')
    a,b,d=st.columns(3)
    a.metric("Fragment length",f'{f["length_bp"]:,} bp')
    b.metric("Graph mapping",c["mapping_status"])
    d.metric("Incident graph checks",len(item["junctions"]))
    with st.expander("Occurrence graph mapping"):
        st.dataframe(pd.DataFrame([c]),hide_index=True)
    with st.expander("Occurrence graph sequence copy number",expanded=True):
        if item["sequence_copy_number"]:
            st.dataframe(pd.DataFrame(item["sequence_copy_number"]),hide_index=True)
            st.caption("Graph CN is the original caller's value per graph sequence edge. Group demand and traversal "
                       "counts refer to the whole selected path, including repeats, not a local abundance estimate.")
        else:
            st.info("Graph copy number not assessed for this snapshot.")
    with st.expander("Occurrence annotation and classifier pieces"):
        rows=item["annotation_pieces"]+item["classifier_pieces"]
        if rows:
            st.dataframe(pd.DataFrame(rows),hide_index=True)
        else:
            st.caption("No plotted pieces for this occurrence. See layer assessment for input availability.")
    with st.expander("Incident junctions and read assessments"):
        st.dataframe(pd.DataFrame(_junction_table(item["junctions"])),hide_index=True)
        st.caption("Shared scan IDs are not independent counts. No read totals are inferred across occurrences.")


def show_multilayer_view(report):
    if report["selected_path"] is None:
        st.info("No reported path is available for multilayer visualisation.")
        return
    try:
        data=build_multilayer_data(report)
    except (ValueError,TypeError,KeyError) as exc:
        st.error(f"Cannot display the selected report snapshot: {exc}")
        return
    st.subheader("Reconstruction viewer")
    a,b,c=st.columns(3)
    a.metric("Reported path length",f'{data["path_length_bp"]:,} bp')
    b.metric("Fragment occurrences",len(data["fragments"]))
    c.metric("Reported path copy count",f'{data["path_copy_count"]:.6g}')
    st.caption(SCOPE)
    token=data["source_report_sha256"][:24]
    cyclic=data["topology"]=="Reported cyclic path"
    layout=st.radio("Reconstruction layout",["Linear tracks","Circular tracks"],horizontal=True,
                    key=f"multilayer_layout_{token}") if cyclic else "Linear tracks"
    by_order={r["order"]:r for r in data["fragments"]}
    def label(order):
        if order is None:
            return "Whole path"
        r=by_order[order]
        return f'{order} · S{r["segment_id"]}{r["orientation"]} · {r["length_bp"]:,} bp'
    chosen=st.selectbox("Inspect fragment occurrence",[None,*by_order],format_func=label,
                        key=f"multilayer_fragment_{token}")
    focus=False
    if chosen is not None and layout=="Linear tracks":
        focus=st.checkbox("Focus selected fragment",value=False,key=f"multilayer_focus_{token}")
    visible=st.multiselect("Visible layers",LAYERS,default=list(LAYERS),key="multilayer_visible_layers")
    labels=st.checkbox("Show labels (fragments and linear intervals)",value=True,key="multilayer_labels")
    with st.expander("Figure settings"):
        profile=st.selectbox("Figure profile",PROFILES,key="multilayer_figure_profile",
            help="Presentation settings only. All graph coordinates and evidence remain unchanged.")
        title=st.text_input("Custom figure title (optional)",max_chars=120,
                           key=f"multilayer_figure_title_{token}")
    fig=None
    try:
        if layout=="Circular tracks":
            fig=make_circular_multilayer_figure(data,visible,labels=labels,selected_fragment=chosen)
        else:
            fig=make_multilayer_figure(data,visible,labels=labels,selected_fragment=chosen,focus=focus)
    except ValueError as exc:
        st.warning(str(exc))
    if fig is not None:
        try:
            publication=prepare_publication_figure(data,fig,visible_layers=visible,layout=layout,
                labels=labels,selected_fragment=chosen,focus=focus,profile=profile,title=title)
            package=build_figure_package(data,publication)
        except (ValueError,TypeError,KeyError) as exc:
            st.warning(f"Cannot prepare figure export: {exc}")
            publication=None
        if publication is not None:
            config=publication["config"]
            st.plotly_chart(publication["figure"],use_container_width=True,config=config,key="multilayer_figure")
            if layout=="Circular tracks":
                st.caption("Rings, outer to inner: Fragments"+''.join(" → "+x for x in LAYERS if x in visible)+
                           ". Overlapping intervals occupy adjacent rings. Blank rings do not imply absence. "
                           "The closure is drawn once at the origin.")
            else:
                st.caption("Drag to zoom. For a cyclic path, both closure markers refer to the same check.")
            st.caption("Hover for retained source coordinates and occurrence IDs. Repeated junction occurrences "
                       "can share a scan ID. No candidate detected does not establish junction or ecDNA absence.")
            st.subheader("Export figure")
            dims=config["toImageButtonOptions"]
            st.caption(f"Use the plot camera for a scalable SVG ({dims['width']:,} × {dims['height']:,} px). "
                       "Use Focus selected fragment for a reproducible cropped viewport; free browser zoom is not saved in the package.")
            st.download_button("Download figure package (ZIP)",package,
                               publication["filename_stem"]+"_figure_package.zip",mime="application/zip",key="multilayer_package")
            st.caption("Includes standalone HTML, figure data, a draft caption, editable Plotly JSON and a checksum manifest. "
                       "SVG is downloaded separately using the plot camera. Review the caption and source/sample metadata before sharing.")
            with st.expander("Individual figure downloads"):
                a,b,c=st.columns(3)
                a.download_button("Interactive figure (HTML)",publication["html"],
                    publication["filename_stem"]+".html",mime="text/html",key="multilayer_html")
                b.download_button("Full figure data (JSON)",publication["figure_data_json"],
                    f'genomeloom_path_{data["path_id"]}_multilayer.json',mime="application/json",key="multilayer_json")
                c.download_button("Draft figure caption (TXT)",publication["caption"],
                    publication["filename_stem"]+"_caption.txt",mime="text/plain",key="multilayer_caption")
            st.caption("All figure data preserve the complete path and hidden layers. Individual candidate read identifiers "
                       "are not included.")
        else:
            fig=None
    if fig is None:
        # Keep a complete data download available if the requested renderer
        # exceeded its mark/ring budget or export preparation failed.
        export=dict(data,visible_layers=list(visible),show_labels=labels,
                    layout=layout,selected_fragment=chosen,focus_selected_fragment=focus)
        st.download_button("Download full figure data (JSON)",json.dumps(export,ensure_ascii=False,indent=2),
            f'genomeloom_path_{data["path_id"]}_multilayer.json',mime="application/json",key="multilayer_json")
    cn=next(r for r in data["track_status"] if r["layer"]==CN_LAYER)
    if CN_LAYER in visible:
        if cn["status"]!="Audited":
            st.info("Graph sequence copy number not assessed — the all-path flow audit did not complete.")
        elif cn["n_negative_occurrences"]:
            st.warning("Negative caller graph CN values are retained as reported; review the flow audit.")
    if chosen is not None:
        _show_fragment(data,chosen)
    with st.expander("Layer assessment and input provenance"):
        st.dataframe(pd.DataFrame(data["track_status"]),hide_index=True)
        st.caption("Source report snapshot SHA-256: "+data["source_report_sha256"])
    with st.expander("Junction occurrence positions"):
        st.dataframe(pd.DataFrame(_junction_table(data["junctions"])),hide_index=True)
