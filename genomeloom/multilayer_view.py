"""Interactive presentation/export of the same integrated report snapshot."""
from __future__ import annotations

import json
import pandas as pd
import streamlit as st

from genomeloom.multilayer_data import build_multilayer_data, LAYERS, SCOPE
from genomeloom.multilayer_plot import make_multilayer_figure, figure_config


def show_multilayer_view(report):
    if report["selected_path"] is None:
        st.info("No reported path is available for multilayer visualisation.")
        return
    try:
        data=build_multilayer_data(report)
    except (ValueError,TypeError,KeyError) as exc:
        st.error(f"Cannot display the selected report snapshot: {exc}")
        return
    st.caption(SCOPE)
    visible=st.multiselect("Visible layers",LAYERS,default=list(LAYERS),key="multilayer_visible_layers")
    labels=st.checkbox("Show fragment and interval labels",value=True,key="multilayer_labels")
    fig=None
    try:
        fig=make_multilayer_figure(data,visible,labels=labels)
    except ValueError as exc:
        st.warning(str(exc))
    b=st
    if fig is not None:
        config=figure_config(data,fig)
        st.plotly_chart(fig,use_container_width=True,config=config,key="multilayer_figure")
        st.caption("Hover for retained source coordinates and occurrence IDs. Drag to zoom; use the plot camera "
                   "to export SVG. Repeated junction occurrences can refer to the same scan ID. Circular "
                   "closure markers at both ends refer to one check, not two. No candidate detected does not "
                   "establish junction or ecDNA absence.")
        a,b=st.columns(2)
        a.download_button("Download interactive figure (HTML)",
            fig.to_html(full_html=True,include_plotlyjs=True,config=config),
            f'genomeloom_path_{data["path_id"]}_multilayer.html',mime="text/html",key="multilayer_html")
    export=dict(data,visible_layers=list(visible),show_labels=labels)
    b.download_button("Download full figure data (JSON)",json.dumps(export,ensure_ascii=False,indent=2),
        f'genomeloom_path_{data["path_id"]}_multilayer.json',mime="application/json",key="multilayer_json")
    st.caption("HTML includes the selected visible layers; JSON retains all plotted-coordinate records and "
               "assessment statuses. Neither export includes individual candidate read identifiers.")
    with st.expander("Layer assessment and input provenance"):
        st.dataframe(pd.DataFrame(data["track_status"]),hide_index=True)
        st.caption("Source report snapshot SHA-256: "+data["source_report_sha256"])
    with st.expander("Junction occurrence positions"):
        rows=[dict(occurrence_id=r["occurrence_id"],check_type=r["check_type"],
                   path_boundaries_bp="; ".join(map(str,r["path_positions0"])),
                   graph_status=r["status"],read_status=r["read_display_status"],
                   scan_id=r["scan_id"],candidate_read_keys=r["n_candidate_read_keys"],
                   partner_observed=r["n_partner_geometry_observed"],SA_only=r["n_SA_only"],
                   coverage_status=r["coverage_status"]) for r in data["junctions"]]
        st.dataframe(pd.DataFrame(rows),hide_index=True)
