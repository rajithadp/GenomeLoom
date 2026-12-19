"""Standalone browser for externally reported AC feature intervals and metadata."""
from __future__ import annotations

import json
from hashlib import sha256
from pathlib import Path

import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from genomeloom.visual_style import TRACK_COLORS, plot_style
from genomeloom.annotation_view import make_annotation_figure
from genomeloom.classifier_features import SCOPE, load_feature_run, project_classifier_feature
from genomeloom.graph_read_evidence import graph_text_sha256
from genomeloom.path_annotations import ORIGINS
from genomeloom.project_inputs import PROFILE_SUFFIX, check_project_profile


def make_reference_figure(intervals, feature, chrom):
    """Show BED spans on a true reference axis, including gaps."""
    rows = [r for r in intervals if r["chrom"] == chrom]
    fig = go.Figure()
    if rows:
        fig.add_trace(go.Bar(x=[r["length_bp"] for r in rows],
                             base=[r["start0"] for r in rows],
                             y=[feature]*len(rows), orientation="h",
                             marker_color=TRACK_COLORS["Classifier feature intervals"], width=.42,
                             customdata=[[r["start0"],r["end0"],r["source_line"]] for r in rows],
                             hovertemplate=(f"{chrom}<br>[%{{customdata[0]:,}}, %{{customdata[1]:,}})"
                                            "<br>BED line %{customdata[2]}<extra></extra>")))
        lo, hi = min(r["start0"] for r in rows), max(r["end0"] for r in rows)
        pad = max(1, (hi-lo)*.04)
        fig.update_xaxes(range=[max(0,lo-pad),hi+pad])
    fig.update_layout(**plot_style(), barmode="overlay", height=220,
                      xaxis_title=f"{chrom} reference position (bp; 0-based half-open)",
                      showlegend=False, margin=dict(l=20,r=25,t=20,b=60))
    return fig


def _frame(rows):
    if not rows:
        st.caption("No rows to display.")
        return
    st.dataframe(pd.DataFrame([{k:json.dumps(v,ensure_ascii=False) if isinstance(v,(dict,list)) else v
                               for k,v in row.items()} for row in rows]), hide_index=True)


def show_classifier_features(cycles, cycles_text, graph_text, cycles_name, graph_name, assembly, project=None, selected_path_id=None):
    st.warning(SCOPE)
    if assembly not in {"GRCh37", "GRCh38"}:
        st.info("Select the declared GRCh37 or GRCh38 paired-input assembly first.")
        return
    pair = dict(cycles_file=cycles_name, graph_file=graph_name,
                cycles_text_sha256=graph_text_sha256(cycles_text),
                graph_text_sha256=graph_text_sha256(graph_text), assembly=assembly)
    if project:
        pair["project_id"] = project["id"]
    identity = sha256(json.dumps(pair,sort_keys=True).encode()).hexdigest()
    key = "classifier_feature_snapshot"
    last = st.session_state.get(key)
    if last is not None and last["pair"] != pair:
        st.session_state.pop(key,None)
    if project:
        if not project["profile_path"]:
            st.info("No classifier profile selected. Clear the project and rescan to select one.")
            return
        profile = Path(project["profile_path"])
        root, prefix = str(profile.parent), profile.name.removesuffix(PROFILE_SUFFIX)
        sample, amp, declared = project["sample"], project["amplicon"], project["assembly"]
        version, confirm = project["classifier_version"] or "", True
        submitted = st.button("Import classifier features", key="project_feature_import_"+identity)
    else:
        with st.form("classifier_features_"+identity):
            root = st.text_input("Classifier local run directory")
            prefix = st.text_input("Classifier output prefix")
            sample = st.text_input("Classifier exact sample_name")
            amp = st.text_input("Classifier exact amplicon_number")
            declared = st.selectbox("Classifier reference assembly", ["Unspecified","GRCh37","GRCh38"])
            version = st.text_input("Classifier version (optional)")
            confirm = st.checkbox("Confirm this run classified the paired AA inputs with the declared sample/reference")
            submitted = st.form_submit_button("Import classifier features")
    if submitted:
        st.session_state.pop(key,None)
        try:
            if not root.strip() or declared != assembly or not confirm:
                raise ValueError("Supply the local run directory, matching assembly and pairing confirmation.")
            if project:
                check_project_profile(project)
            data = load_feature_run(root.strip(), prefix=prefix, sample=sample, amplicon=amp,
                                    assembly=declared, confirmed=confirm,
                                    classifier_version=version or None, graph_name=graph_name)
            if project and data["profile"]["raw_file_sha256"] != project["profile_sha256"]:
                raise ValueError("Selected classifier profile changed; clear project and rescan.")
            st.session_state[key] = dict(pair=pair, data=data)
        except (OSError, UnicodeError, ValueError) as exc:
            st.error(f"Cannot import classifier features: {exc}")
            return
    snapshot = st.session_state.get(key)
    if snapshot is None:
        return
    data = snapshot["data"]
    st.caption("Last imported snapshot. Reimport to refresh classifier outputs.")
    st.caption(f'{data["declared_sample"]} · {data["declared_amplicon"]} · {data["declared_assembly"]}')
    options = {f["feature"]:f for f in data["features"]}
    _frame([dict(feature=f["feature"], BED_status=f["bed"]["status"],
                 chromosomes=", ".join(f["chromosomes"]), interval_rows=f["n_intervals"],
                 unique_reference_bp=f["unique_reference_bp"],
                 feature_properties_status=f["metadata"]["basic_properties"]["status"])
            for f in options.values()])
    selected = st.selectbox("Classifier feature to inspect", list(options),
                            key="classifier_feature_choice_"+identity)
    f = options[selected]
    if f["bed"]["status"] == "Not_assessed":
        st.warning(f"BED not assessed: {f['bed']['error']}")
    else:
        a,b = st.columns(2)
        a.metric("BED interval rows", f["n_intervals"])
        b.metric("Unique reference span", f'{f["unique_reference_bp"]:,} bp')
        if f["chromosomes"]:
            chrom = st.selectbox("Reference chromosome",f["chromosomes"],
                                 key="feature_chrom_"+identity+"_"+selected)
            st.plotly_chart(make_reference_figure(f["intervals"],selected,chrom),
                            use_container_width=True,key="classifier_reference_figure")
        _frame(f["intervals"])
    for kind,label in [("basic_properties","Classifier-reported properties"),
                       ("complexity","Classifier-reported complexity"),
                       ("genes","Classifier-reported genes"),
                       ("context","Classifier-reported context"),
                       ("graph_links","Reported feature-to-graph links")]:
        section = f["metadata"][kind]
        with st.expander(label, expanded=kind=="genes"):
            st.caption(section["status"])
            error = data["metadata_sources"][kind]["error"]
            if error:
                st.warning(error)
            if section["status"] == "Ambiguous_match":
                st.warning("Multiple records share the exact key. All matches retained; none selected as authoritative.")
            if kind=="graph_links":
                st.caption("Path fields are retained verbatim; only graph basename agreement is shown. No path from this table is opened.")
                if any(r["declared_graph_basename_matches"] is False for r in section["rows"]):
                    st.warning("At least one reported graph basename differs from the declared graph. Review input pairing.")
            _frame([{"import_source_line":r["source_line"], **r["reported_row"],
                     **({"declared_graph_basename_matches":r["declared_graph_basename_matches"]}
                        if kind=="graph_links" else {})} for r in section["rows"]])
    st.subheader("Spatial overlap with an original AA path")
    st.caption("BED reference intervals are half-open. Select the cycles origin from caller provenance; coordinate overlap does not assign a classifier label to the path.")
    overlap = None
    if cycles.paths and f["bed"]["status"] in {"Parsed","No_intervals"}:
        paths = {p.id:p for p in cycles.paths}
        chosen = selected_path_id if selected_path_id is not None else st.selectbox("Path for spatial overlap",list(paths),
                              format_func=lambda i:f"Path {i} — {paths[i].topology}",
                              key="feature_overlap_path_"+identity)
        if project:
            origin = project["origin"]
            st.caption("Loaded project AA origin: " + (origin or "Unspecified"))
        else:
            origin = st.selectbox("Declared original AA cycles origin",[None,*ORIGINS],
                                  format_func=lambda x:x or "Unspecified (no overlap calculation)",
                                  key="feature_overlap_origin_"+identity)
        if origin is not None:
            try:
                overlap = project_classifier_feature(f,paths[chosen],origin=origin,
                                                    path_assembly=assembly,
                                                    feature_assembly=data["declared_assembly"])
            except ValueError as exc:
                st.warning(str(exc))
            if overlap:
                a,b = st.columns(2)
                a.metric("Unique reference overlap", f'{overlap["unique_reference_overlap_bp"]:,} bp')
                b.metric("Path occurrence overlap", f'{overlap["path_occurrence_overlap_bp"]:,} bp')
                st.caption("Unique reference overlap excludes repeated sequence. Path occurrence overlap counts repeat traversals but unions overlapping BED pieces per path coordinate.")
                st.plotly_chart(make_annotation_figure(overlap["fragments"],overlap["pieces"],paths[chosen].circular),
                                use_container_width=True,key="classifier_path_overlap_figure")
                _frame(overlap["pieces"])
    else:
        st.info("Spatial overlap is unavailable without an assessed BED and reported paths.")
    with st.expander("Source provenance"):
        st.json({k:v for k,v in data.items() if k!="features"})
        st.json(pair)
    export = dict(feature_run=data, paired_inputs=pair, selected_feature=f["feature_id"],
                  selected_spatial_overlap=overlap)
    st.download_button("Download classifier features and overlap (JSON)",
                       json.dumps(export,indent=2,ensure_ascii=False),
                       "genomeloom_classifier_features.json",mime="application/json")
