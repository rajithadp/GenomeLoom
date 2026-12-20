"""Guided local sequencing workflow, separate from advanced caller inspection."""
from __future__ import annotations

import json
from pathlib import Path
import pandas as pd
import streamlit as st

from genomeloom.analysis_job import (
    ACTIVE, ENGINE, ENGINE_VERSION, GIB, SCOPE, enabled, load_completed,
    preflight, read_job, request_cancel, start_job, tail_log,
)
from genomeloom.native_workspace_data import (
    demo_inventory, path_inventory_table, path_rows, path_tsv, selected_path,
)
from genomeloom.native_workspace_view import make_native_figure
from genomeloom.topology_style import topology_plot_config

_RUN="guided_analysis_run"
_CHECKED="guided_analysis_preflight"


def _results(inv,token,*,example=False):
    st.subheader("Candidate ecDNA results")
    if example:
        st.info("Invented demonstration. No sequencing file was analysed and no caller was run.")
    a,b,c=st.columns(3)
    a.metric("Reported candidate circles",inv["n_paths"])
    b.metric("Fragment occurrences",inv["n_fragment_occurrences"])
    c.metric("Reference",inv["declared_assembly"] or "Unresolved")
    st.caption("Native Decoil records; estimated proportions are the caller's abundance values, not path copy counts.")
    if not inv["paths"]:
        st.info("The filtered output contains no candidate circles. This does not establish ecDNA absence.")
    else:
        paths={p["record_id"]:p for p in inv["paths"]}
        record=st.selectbox("Select candidate circle",list(paths),format_func=lambda i:
            f'{i} · {paths[i]["traversal_length_bp"]:,} bp · {paths[i]["n_fragment_occurrences"]} fragments',
            key="guided_circle_"+token)
        path=selected_path(inv,record)
        a,b,c=st.columns(3)
        a.metric("Reported traversal length",f'{path["traversal_length_bp"]:,} bp')
        b.metric("Fragments",path["n_fragment_occurrences"])
        c.metric("Estimated proportion",", ".join(path["abundance"]["raw_values"]))
        layout=st.radio("Architecture",["Circular","Linear"],horizontal=True,key="guided_layout_"+token)
        try:
            fig=make_native_figure(inv,record,circular_layout=layout=="Circular")
            if example:
                fig.update_layout(title="Invented demonstration")
            st.plotly_chart(fig,use_container_width=True,config=topology_plot_config(),
                            key="guided_plot_"+token)
        except ValueError as exc:
            st.warning(str(exc))
        with st.expander("Selected circle: fragment and native metadata"):
            st.dataframe(pd.DataFrame(path_rows(inv,record)),hide_index=True)
            meta=path["native_metadata"]
            st.caption("Native summary status: "+meta["summary_status"])
            if meta["summary_matches"]:
                st.dataframe(pd.DataFrame([r["raw_fields"] for r in meta["summary_matches"]]),hide_index=True)
            if not example:
                st.caption("Original reference coordinate origin remains unresolved. Native fragment order and lengths are retained.")
        st.download_button("Download selected fragments (TSV)",path_tsv(inv,record),
            "genomeloom_candidate_fragments.tsv",mime="text/tab-separated-values",key="guided_tsv_"+token)
        with st.expander("All candidate circles"):
            st.dataframe(pd.DataFrame(path_inventory_table(inv)),hide_index=True)
    st.download_button("Download candidate inventory (JSON)",json.dumps(inv,allow_nan=False,indent=2),
        "genomeloom_candidate_inventory.json",mime="application/json",key="guided_json_"+token)
    st.caption(SCOPE)


def _show_run(path):
    try:
        root,job,state=read_job(path)
    except (OSError,ValueError,TypeError,KeyError) as exc:
        st.error(f"Cannot open run: {exc}")
        return
    p=job["prepared"]
    st.subheader(f'Analysis · {p["sample"]}')
    st.caption(f'{p["platform"]} · {p["assembly"]} · Decoil {p["engine"]["version"]}')
    st.text(str(root))
    status=state["status"]
    if status=="Completed":
        st.success(state.get("message",status))
    elif status in ACTIVE:
        st.info(state.get("message",status))
    elif status=="Cancelled":
        st.warning(state.get("message",status))
    else:
        st.error(state.get("message",status))
    st.caption(f'Status: {status} · Last worker update: {state["updated_at"]}')
    if status in ACTIVE:
        a,b=st.columns(2)
        a.button("Refresh status",key="guided_refresh")
        if b.button("Stop analysis",key="guided_cancel",disabled=not enabled()):
            try:
                request_cancel(root)
                st.info("Stop requested. Refresh to see the final status; partial output will not be assessed.")
            except (OSError,ValueError) as exc:
                st.error(str(exc))
        st.caption("The job runs independently of the browser. Refresh to read the latest status and engine log. "
                   "If updates remain unchanged for several minutes, inspect worker.log; a stale status is not proof of an active process.")
    with st.expander("Engine log",expanded=status in ACTIVE or status not in ("Completed","Cancelled")):
        st.code(tail_log(root) or "Engine output is not available yet.",language=None)
    with st.expander("Run provenance"):
        st.json(job,expanded=False)
        st.download_button("Download run metadata (JSON)",json.dumps({"job":job,"status":state},indent=2),
            "genomeloom_run_metadata.json",mime="application/json",key="guided_run_metadata")
    if status=="Completed":
        try:
            inv=load_completed(root)
            _results(inv,root.name)
        except (OSError,ValueError,TypeError,KeyError) as exc:
            st.error(f"Cannot verify reported candidate records: {exc}")


def _new_analysis():
    if enabled() and _RUN in st.session_state:
        if st.button("Close run view (retain files and running job)",key="guided_close_run"):
            st.session_state.pop(_RUN,None)
            st.session_state.pop(_CHECKED,None)
            st.rerun()
        _show_run(st.session_state[_RUN])
        return
    if not enabled():
        st.info("Local execution is disabled. Start GenomeLoom from your own local terminal with "
                "GENOMELOOM_ENABLE_ANALYSIS=1 to enable preflight and analysis.")
        st.code("GENOMELOOM_ENABLE_ANALYSIS=1 genomeloom --server.address 127.0.0.1",language="bash")
    with st.form("guided_analysis_form"):
        st.subheader("Sequencing data")
        sample=st.text_input("Sample name",placeholder="COLO320DM",key="guided_sample")
        bam=st.text_input("Local coordinate-sorted BAM file",placeholder="/home/user/data/sample.bam",key="guided_bam")
        st.caption("The adjacent BAM index is detected automatically. Local paths avoid uploading or duplicating large sequencing files.")
        a,b=st.columns(2)
        a.selectbox("Sequencing platform",["Oxford Nanopore"],key="guided_platform")
        assembly=b.selectbox("Reference assembly",["GRCh38","GRCh37"],key="guided_assembly")
        reference=st.text_input("Local reference FASTA file",placeholder="/home/user/references/GRCh38.fa",
                                key="guided_reference")
        st.caption("Use the matching uncompressed FASTA with its existing .fai index.")
        output=st.text_input("Run output folder",value=str(Path.home()/"genomeloom_runs"),key="guided_output")
        with st.expander("Engine and optional settings"):
            st.caption(f"Reconstruction engine: {ENGINE} · version {ENGINE_VERSION}. Install in a separate Conda environment before use.")
            env=st.text_input("Decoil Conda environment",value="envdecoil",key="guided_environment")
            threads=st.number_input("CPU threads",min_value=1,max_value=32,value=4,step=1,key="guided_threads")
            gtf=st.text_input("Optional uncompressed gene GTF path",key="guided_gtf")
            st.caption("The reconstruction engine's native defaults are used. Sequence FASTA output is skipped to save storage.")
        confirmed=st.checkbox("I confirm this is Oxford Nanopore whole-genome sequencing, and the sample and reference match.",
                              key="guided_confirm")
        check=st.form_submit_button("Check inputs and engine",type="primary",disabled=not enabled())
    if check:
        st.session_state.pop(_CHECKED,None)
        try:
            with st.spinner("Checking BAM index, reference compatibility, free disk space and installed engine…"):
                prepared=preflight(sample=sample,assembly=assembly,bam_path=bam,reference_path=reference,
                    output_root=output,environment=env,threads=int(threads),annotation_path=gtf,confirmed=confirmed)
            st.session_state[_CHECKED]=prepared
        except (OSError,ValueError,ImportError,RuntimeError) as exc:
            st.error(f"Preflight failed: {exc}")
    prepared=st.session_state.get(_CHECKED)
    if prepared:
        st.success("Input and engine preflight passed. No reconstruction has been run yet.")
        a,b,c=st.columns(3)
        a.metric("BAM size",f'{prepared["inputs"]["bam"]["bytes"]/GIB:.2f} GiB')
        b.metric("Reference contigs matched",prepared["reference_check"]["n_bam_contigs"])
        c.metric("Detected free space",f'{prepared["storage"]["minimum_free_bytes"]/GIB:.1f} GiB')
        st.markdown("**Checked inputs**")
        st.text(f'Sample: {prepared["sample"]} · {prepared["assembly"]}\n'
                f'BAM: {prepared["inputs"]["bam"]["path"]}\n'
                f'Reference: {prepared["inputs"]["reference"]["path"]}\n'
                f'Output: {prepared["output_root"]}\n'
                f'Engine: Decoil {prepared["engine"]["version"]} ({prepared["engine"]["environment"]})')
        st.caption("Run starts only the checked input snapshot. Re-check after changing any field. "
                   "15 GiB free is a minimum launch reserve, not a workload size estimate; the worker requests a stop below 5 GiB.")
        if st.button("Run ecDNA analysis",type="primary",key="guided_run_button",disabled=not enabled()):
            try:
                job=start_job(prepared)
                st.session_state[_RUN]=str(job)
                st.session_state.pop(_CHECKED,None)
                st.rerun()
            except (OSError,ValueError,RuntimeError) as exc:
                st.error(f"Run could not start: {exc}")


def show_analysis():
    st.title("ecDNA analysis")
    st.caption("Automatically discover amplified regions and generate GenomeLoom candidates from indexed BAM, inspect manually selected regions or run the separate external Decoil workflow.")
    st.warning("Research use only. Candidate ecDNA predictions require experimental validation and do not establish physical ecDNA localisation.")
    mode=st.radio("Workflow",["Automatic analysis (GenomeLoom)","Open saved GenomeLoom results","GenomeLoom reconstruction","New analysis (Decoil)","Open previous run","Example results"],
                  horizontal=True,key="guided_workflow")
    if mode=="Automatic analysis (GenomeLoom)":
        from genomeloom.automatic_discovery_view import show_automatic_analysis
        from genomeloom.reconstruction_view import _results as render_generated_results
        show_automatic_analysis(render_generated_results)
    elif mode=="Open saved GenomeLoom results":
        from genomeloom.saved_results_view import show_saved_results
        show_saved_results()
    elif mode=="GenomeLoom reconstruction":
        from genomeloom.reconstruction_view import show_reconstruction
        show_reconstruction()
    elif mode=="Example results":
        _results(demo_inventory("Decoil"),"example",example=True)
    elif mode=="Open previous run":
        if not enabled():
            st.info("Opening local run directories requires GENOMELOOM_ENABLE_ANALYSIS=1 on your own machine.")
            return
        path=st.text_input("GenomeLoom run folder",key="guided_open_path")
        if st.button("Open run",key="guided_open_run"):
            st.session_state.pop(_RUN,None)
            st.session_state.pop(_CHECKED,None)
            try:
                root,_,_=read_job(path)
                st.session_state[_RUN]=str(root)
            except (OSError,ValueError,TypeError,KeyError) as exc:
                st.error(f"Cannot open run: {exc}")
        if st.session_state.get(_RUN):
            _show_run(st.session_state[_RUN])
    else:
        _new_analysis()
