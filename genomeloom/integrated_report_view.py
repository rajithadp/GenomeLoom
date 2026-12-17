"""One input selection and one report snapshot, using established audit modules."""
from __future__ import annotations

import json
from hashlib import sha256
import pandas as pd
import streamlit as st

from genomeloom.amplicon_view import make_path_figure
from genomeloom.annotation_view import DEMO_GTF, DEMO_BED, make_annotation_figure
from genomeloom.graph_read_evidence import ORIGINS, graph_text_sha256
from genomeloom.integrated_report import (
    SCOPE, build_amplicon_report, build_report_bundle, report_summary, report_tables,
)
from genomeloom.junction_evidence import Settings
from genomeloom.classifier_profiles import SCOPE as CLASSIFIER_SCOPE
from genomeloom.classifier_features import SCOPE as FEATURE_SCOPE
from genomeloom.project_inputs import check_project_profile


def _frame(rows, columns=None):
    if not rows:
        st.caption("No rows included. Refer to the assessment status.")
        return
    frame=pd.DataFrame([{k:json.dumps(v,ensure_ascii=False) if isinstance(v,(dict,list)) else v
                         for k,v in r.items()} for r in rows])
    st.dataframe(frame.reindex(columns=columns) if columns else frame,hide_index=True)


def show_integrated_report(cycles, cycles_text, graph_text, cycles_name, graph_name, assembly, project=None, selected_path_id=None, visual_only=False):
    if visual_only:
        st.caption("Reuses the selected path’s integrated evidence report. Generate a snapshot only if needed; "
                   "changing layers or zooming will not rerun analyses.")
    else:
        st.caption("Create an exportable snapshot for one selected reported path, with all-path copy-number flow context.")
    st.warning(SCOPE)
    by_id={p.id:p for p in cycles.paths}
    if by_id:
        path_id=selected_path_id if selected_path_id is not None else st.selectbox("Report path",list(by_id),format_func=lambda i:f"Path {i} — {by_id[i].topology}",
                             key="report_path_id")
    else:
        path_id=None
        st.info("No reported paths. The report can describe input inventory and graph capacity only.")
    synthetic=assembly=="Synthetic"
    origin=project["origin"] if project else ("1-based inclusive" if synthetic else st.selectbox("Report paired-input coordinate origin",
             [None,*ORIGINS],format_func=lambda x:x or "Unspecified (no spatial/read projection)",key="report_origin"))
    if synthetic:
        st.info("Invented demonstration. Annotation examples are invented; BAM scanning is disabled.")
    selection=dict(cycles_file=cycles_name,graph_file=graph_name,
                   cycles_digest=graph_text_sha256(cycles_text),graph_digest=graph_text_sha256(graph_text),
                   assembly=assembly,path_id=path_id,origin=origin)
    if project:
        selection["project_id"]=project["id"]
    identity=sha256(json.dumps(selection,sort_keys=True).encode()).hexdigest()
    result_key="integrated_amplicon_snapshot"
    last=st.session_state.get(result_key)
    if last is not None and last["selection"]!=selection:
        st.session_state.pop(result_key,None)
        last=None
    configure=True
    if visual_only and last is not None:
        configure_key="multilayer_configure_"+identity
        if st.session_state.pop("multilayer_close_configure",None)==configure_key:
            st.session_state.pop(configure_key,None)
        configure=st.checkbox("Configure or regenerate evidence snapshot",key=configure_key)
    submitted=False
    if configure:
        with st.form("report_form_"+identity):
            options=bool(by_id) and not synthetic and assembly in ("GRCh37","GRCh38") and origin in ORIGINS
            sample=project["sample"] if project else st.text_input("Report declared paired-input sample",disabled=synthetic)
            confirmed=st.checkbox("Confirm paired inputs and any selected evidence use the declared sample/reference and coordinate convention",
                                  disabled=not options)
            genes=st.text_input("Report local gene GTF path (optional)",disabled=not options)
            bed=st.text_input("Report local regulatory BED path (optional)",disabled=not options)
            annotation_assembly=st.selectbox("Report annotation assembly",["Unspecified","GRCh37","GRCh38"],disabled=not options)
            st.caption("Local text or gzip GTF/BED supported. Leave a field blank to omit that evidence track.")
            bam=st.text_input("Report local indexed BAM path (optional)",disabled=not options)
            bam_sample=st.text_input("Report declared BAM sample",disabled=not options)
            bam_assembly=st.selectbox("Report BAM assembly",["Unspecified","GRCh37","GRCh38"],disabled=not options)
            classifier_options=not synthetic and assembly in ("GRCh37","GRCh38")
            with st.expander("External AmpliconClassifier profile (optional)"):
                if project:
                    classifier_file=project["profile_path"] or ""
                    classifier_amplicon=project["amplicon"]
                    classifier_assembly=project["assembly"]
                    classifier_version=project["classifier_version"] or ""
                    classifier_confirmed=bool(classifier_file)
                    if classifier_file:
                        st.caption("Using the profile selected in the loaded project.")
                    else:
                        st.caption("No classifier profile selected in the loaded project.")
                    include_features=st.checkbox("Include classifier feature intervals and metadata",
                                                 value=bool(classifier_file),disabled=not classifier_file)
                else:
                    st.caption("Import a local *_amplicon_classification_profiles.tsv. Enter the exact sample_name above and amplicon_number below (e.g. amplicon3, not the selected path ID). No coordinate conversion is used.")
                    classifier_file=st.text_input("Report local classification profile TSV path",disabled=not classifier_options)
                    classifier_amplicon=st.text_input("Report classifier amplicon_number",disabled=not classifier_options)
                    classifier_assembly=st.selectbox("Report classifier assembly",["Unspecified","GRCh37","GRCh38"],disabled=not classifier_options)
                    classifier_version=st.text_input("Report classifier version (optional)",disabled=not classifier_options)
                    classifier_confirmed=st.checkbox("Confirm classifier used these paired AA inputs and declared sample/reference",disabled=not classifier_options)
                    include_features=st.checkbox("Include classifier feature intervals and metadata",
                                                 disabled=not classifier_options)
                    if classifier_options:
                        st.caption("Uses the sibling outputs next to the named classifier profile; no extra file paths are needed. "
                                   "Declare the original AA coordinate origin above to also calculate feature overlap.")
                st.caption(CLASSIFIER_SCOPE)
            with st.expander("Report read-evidence settings"):
                a,b=st.columns(2)
                with a:
                    tolerance=st.number_input("Report endpoint tolerance (bp)",0,100000,100,disabled=not options)
                    window=st.number_input("Report fetch window radius (bp)",0,100000,1000,disabled=not options)
                    mapq=st.number_input("Report minimum MAPQ",0,254,20,disabled=not options)
                with b:
                    aligned=st.number_input("Report minimum aligned bases",min_value=1,value=100,disabled=not options)
                    gap=st.number_input("Report maximum query gap (bp)",min_value=0,value=200,disabled=not options)
                    overlap=st.number_input("Report maximum query overlap (bp)",min_value=0,value=100,disabled=not options)
                limit=st.number_input("Report maximum unique junction scans",1,500,50,disabled=not options)
            submitted=st.form_submit_button("Generate integrated evidence report")
    if submitted:
        st.session_state.pop(result_key,None)
        files=[]
        if options:
            if genes.strip():
                files.append((genes.strip(),"GTF","Genes"))
            if bed.strip():
                files.append((bed.strip(),"BED","Regulatory intervals"))
        demo=((DEMO_GTF,"GTF","Genes"),(DEMO_BED,"BED","Regulatory intervals")) if synthetic and by_id else ()
        try:
            if project and classifier_file:
                check_project_profile(project)
            settings=Settings(tolerance=int(tolerance),window=int(window),min_mapq=int(mapq),
                              min_aligned_bases=int(aligned),max_query_gap=int(gap),max_query_overlap=int(overlap))
            with st.spinner("Generating selected path report and all-path flow audit…"):
                report=build_amplicon_report(cycles_text,graph_text,cycles_file=cycles_name,graph_file=graph_name,
                        assembly=assembly,path_id=path_id,origin=origin,sample=sample if not synthetic else None,
                        confirmed=confirmed if options else False,annotation_files=files,annotation_assembly=annotation_assembly,
                        demo_annotations=demo,bam_path=bam.strip() if options and bam.strip() else None,
                        bam_sample=bam_sample,bam_assembly=bam_assembly,settings=settings,max_unique_junctions=int(limit),
                        classifier_file=classifier_file.strip() if classifier_options and classifier_file.strip() else None,
                        classifier_amplicon=classifier_amplicon,classifier_assembly=classifier_assembly,
                        classifier_version=classifier_version,classifier_confirmed=classifier_confirmed,
                        include_classifier_features=classifier_options and include_features)
                if project:
                    if classifier_file and (report["classifier"]["status"] != "Matched" or
                            report["classifier"]["raw_file_sha256"] != project["profile_sha256"]):
                        raise ValueError("Selected classifier profile changed; clear project and rescan.")
                    report["provenance"]["project_selection"] = {
                        k:v for k,v in project.items() if k not in ("root","cycles_text","graph_text","profile_path")
                    }
                bundle=build_report_bundle(report)
        except (ValueError,OSError,RuntimeError,ImportError,OverflowError) as exc:
            st.error(f"Cannot generate report: {exc}")
            return
        st.session_state[result_key]=dict(selection=selection,report=report,bundle=bundle)
        if visual_only:
            # Close the generation form after success; the same report stays
            # available in both views without rescanning optional inputs.
            configure_key="multilayer_configure_"+identity
            # This widget may already exist in the current run. Reset via a
            # callback-free one-shot flag before constructing it next time.
            st.session_state["multilayer_close_configure"]=configure_key
            st.rerun()
    snapshot=st.session_state.get(result_key)
    if snapshot is None:
        return
    report=snapshot["report"]
    if visual_only:
        from genomeloom.multilayer_view import show_multilayer_view
        st.caption("Last generated report snapshot. Open Integrated report for its full evidence bundle.")
        show_multilayer_view(report)
        return
    st.subheader("Integrated evidence report")
    st.caption("Last generated snapshot. Form edits are applied only after regenerating. No BAM rescan is performed while reviewing the report.")
    st.warning("Full report exports include candidate read identifiers when BAM evidence is requested. Share only if authorized.")
    st.download_button("Download integrated report bundle (ZIP)",snapshot["bundle"],"genomeloom_amplicon_evidence.zip",
                       mime="application/zip",key="integrated_report_zip")
    p=report["selected_path"]
    if p:
        a,b,c=st.columns(3)
        a.metric("Reported length",f"{p['length_bp']:,} bp")
        b.metric("Fragment occurrences",p["n_fragments"])
        c.metric("Reported path copy count",f"{p['path_copy_count']:g}")
        st.plotly_chart(make_path_figure(by_id[path_id]),use_container_width=True,key="report_topology")
    # Keep optional or unavailable values explicit, rather than a numeric zero.
    _frame([dict(measure=r["measure"],value="Not assessed / unavailable" if r["value"] is None else str(r["value"]))
            for r in report_summary(report)])
    tables=report_tables(report)
    with st.expander("External classifier — amplicon level",expanded=bool(tables["classifier_provenance"])):
        classifier=report["classifier"]
        st.caption(classifier["scope"])
        if classifier["error"]:
            st.warning(classifier["error"])
        for warning in classifier["warnings"]:
            st.warning(warning)
        if classifier["reported_row"] is not None:
            _frame([dict(field=k,reported_value=v if v else "(blank)") for k,v in classifier["reported_row"].items()])
        else:
            st.caption(f"Profile status: {classifier['status']}")
        if tables["classifier_provenance"]:
            _frame([dict(field=k,value=json.dumps(v,ensure_ascii=False) if isinstance(v,(dict,list)) else str(v))
                    for k,v in tables["classifier_provenance"][0].items()])
    if report.get("classifier_features"):
        section=report["classifier_features"]
        with st.expander("Classifier features — reference intervals and selected path",expanded=True):
            st.caption(FEATURE_SCOPE)
            st.caption(f"Feature import: {section['status']}")
            if section["error"]:
                st.warning(section["error"])
            for warning in section["warnings"]:
                st.warning(warning)
            run=section["feature_run"]
            if run:
                _frame(tables["classifier_feature_inventory"],
                       ["feature","bed_status","chromosomes","n_intervals","unique_reference_bp"])
                _frame(tables["classifier_feature_path_summary"],
                       ["feature","status","unique_reference_overlap_bp","path_occurrence_overlap_bp",
                        "feature_reference_fraction","path_overlap_fraction","error"])
                features={f["feature_id"]:f for f in run["features"]}
                picked=st.selectbox("Inspect classifier feature in this snapshot",list(features),
                                    format_func=lambda key:features[key]["feature"],
                                    key="report_feature_choice_"+identity)
                feature=features[picked]
                assessment=next(o for o in section["selected_path_overlaps"] if o["feature_id"]==picked)
                projection=assessment["projection"]
                if projection is not None and path_id is not None:
                    st.plotly_chart(make_annotation_figure(projection["fragments"],projection["pieces"],
                                                            by_id[path_id].circular),
                                    use_container_width=True,key="report_classifier_feature_overlap")
                else:
                    st.caption(f"Spatial overlap: {assessment['status']}")
                _frame(feature["intervals"],["chrom","start0","end0","length_bp","source_line"])
                for kind,label in [("basic_properties","Feature properties"),("complexity","Complexity"),
                                   ("genes","Reported genes"),("context","Reported context"),
                                   ("graph_links","Reported graph links")]:
                    metadata=feature["metadata"][kind]
                    st.markdown(f"**{label}** — {metadata['status']}")
                    if run["metadata_sources"][kind]["error"]:
                        st.warning(run["metadata_sources"][kind]["error"])
                    rows=[{"import_source_line":r["source_line"],**r["reported_row"]}
                          for r in metadata["rows"]]
                    _frame(rows)
    with st.expander("Structural checks"):
        _frame(tables["junction_checks"],["check_type","order","vertex_a","vertex_b","status","candidate_graph_lines"])
        _frame(tables["fragment_checks"])
    with st.expander("Copy-number flow — all reported paths"):
        st.caption("Selected path demand is its contribution; reported path demand sums all paths. Allocation is not evaluated on the selected path alone.")
        if report["flow"]["error"]:
            st.warning(report["flow"]["error"])
        _frame([report["flow"]["summary"]] if report["flow"]["summary"] else [])
        _frame(tables["flow_selected_groups"],["group_type","vertex_a","vertex_b","graph_CN","reported_path_demand",
                       "selected_path_demand","review_status"])
    with st.expander("Annotation projection"):
        if report["annotations"].get("error"):
            st.warning(report["annotations"]["error"])
        _frame(tables["annotation_tracks"])
        _frame(tables["annotation_summaries"])
    with st.expander("Path-wide read evidence"):
        if report["reads"]["error"]:
            st.warning(report["reads"]["error"])
        _frame(tables["read_unique_scans"])
        _frame(tables["read_occurrences"])
    with st.expander("Report provenance"):
        st.json(report["provenance"])
