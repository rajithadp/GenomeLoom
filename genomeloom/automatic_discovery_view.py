"""Direct automatic local BAM workflow, separated from imported caller inspection."""
from __future__ import annotations

import hashlib
import json
from collections import defaultdict

import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from genomeloom.analysis_job import enabled, _same_inputs
from genomeloom.automatic_discovery import METHOD, SCOPE, discover_bam, reconstruct_discovered
from genomeloom.adaptive_discovery import (
    SCOPE as ADAPTIVE_SCOPE, discover_adaptive_bam, reconstruct_adaptive_discovered,
)
from genomeloom.visual_style import chromosome_color, plot_style
from genomeloom.bam_reconstruction import EvidenceSettings
from genomeloom.breakpoint_clustering import MAX_BREAKPOINT_TOLERANCE_BP

_SNAPSHOT = "automatic_discovery_result"


def _depth_figure(report):
    groups = defaultdict(list)
    for chrom, start, end, bases in report["depth_windows"]:
        groups[chrom].append((start, end, bases))
    fig = go.Figure()
    offset, ticks, names = 0, [], []
    for chrom, length in report["autosome_lengths"].items():
        rows = groups[chrom]
        fig.add_trace(go.Scattergl(x=[offset+(a+b)/2 for a,b,n in rows],
            y=[n/(b-a) for a,b,n in rows], mode="markers", name=chrom, showlegend=False,
            marker=dict(size=4,color=chromosome_color(chrom)),
            customdata=[[chrom,a,b,n] for a,b,n in rows],
            hovertemplate="%{customdata[0]}:[%{customdata[1]:,}, %{customdata[2]:,})<br>Depth %{y:.3f}×<extra></extra>"))
        ticks.append(offset+length/2)
        names.append(chrom.removeprefix("chr"))
        offset+=length
    fig.add_hline(y=report["threshold"],line_dash="dash",line_color="#7f7f7f",
                  annotation_text="Discovery threshold",annotation_position="top left")
    fig.update_layout(**plot_style(),height=400,margin=dict(l=45,r=20,t=20,b=60),
        xaxis=dict(tickmode="array",tickvals=ticks,ticktext=names,title="Autosome"),
        yaxis=dict(title="Primary alignment depth (×)",rangemode="tozero"))
    return fig


def _json(value):
    return json.dumps(value,indent=2,allow_nan=False)



def _show_adaptive_discovery(raw):
    plan=raw["plan"]
    diag=raw["linkage_diagnostics"]
    st.subheader("Adaptive fine-scale discovery")
    st.caption(f"{raw['n_fine_windows']:,} fine-scale depth windows · 10 kb resolution")
    a,b,c=st.columns(3)
    a.metric("Additional fine-scale seeds",len(raw["additional_seeds"]))
    b.metric("Seeds with verified record linkage",diag["seeds_with_verified_links"])
    c.metric("Selected fine-scale seeds",plan["n_selected_fine_seeds"])
    st.caption(f"{diag['seeds_meeting_link_threshold']} seed(s) met the two-read-key screening threshold. "
               f"{len(raw['coarse_discovery']['plan']['regions'])} → {len(plan['regions'])} merged selected regions. "
               "Linkage verifies a matching alignment geometry, not an accepted variant junction.")
    columns=["rank","chrom","start0","end0","mean_depth","verified_read_keys",
             "padded_start0","padded_end0","status","reason","seed_fully_in_selected_regions"]
    decisions=plan["seed_decisions"]
    selected=[s for s in decisions if s["status"]=="Selected"]
    if selected:
        st.write("Selected fine-scale seeds")
        st.dataframe(pd.DataFrame(selected)[columns],hide_index=True)
    else:
        st.info("No additional fine seed was selected. The original coarse region plan is retained.")
    if decisions:
        with st.expander("All fine-scale seed decisions"):
            st.dataframe(pd.DataFrame(decisions)[columns],hide_index=True)
            st.caption("Unselected seeds are not certified irrelevant. Some may already be covered by other selected regions.")
    with st.expander("Fine-scale linkage diagnostics"):
        st.json(diag)

def show_automatic_analysis(render_results):
    st.subheader("Automatic GenomeLoom analysis")
    st.caption("Local indexed ONT whole-genome BAM → autosomal depth discovery → bounded reconstruction → candidate visualization")
    st.warning("Experimental research workflow. No external ecDNA caller is run, and the output does not establish physical ecDNA localisation.")
    if not enabled():
        st.info("Local BAM access is disabled. Start GenomeLoom on your own machine with:")
        st.code("GENOMELOOM_ENABLE_ANALYSIS=1 genomeloom --server.address 127.0.0.1",language="bash")
        return
    st.caption("Use an existing local BAM and adjacent BAI. This workflow does not align FASTQ files or upload large sequencing files to a server.")
    path=st.text_input("Local coordinate-sorted BAM path",placeholder="/home/user/data/sample.bam",key="automatic_bam_path")
    a,b=st.columns(2)
    sample=a.text_input("Sample identifier",placeholder="COLO320DM",key="automatic_sample")
    assembly=b.selectbox("Reference assembly",["GRCh38","GRCh37","Synthetic"],key="automatic_assembly")
    confirmed=st.checkbox("I confirm this indexed BAM contains unpaired ONT genomic reads for the declared sample and reference (or an explicitly invented fixture).",
                          key="automatic_confirm")
    adaptive=st.checkbox("Also discover short amplified fragments (experimental)",
                         key="automatic_adaptive", value=False,
                         help="Use 10 kb windows and actual-record linkage to prioritize additional regions. "
                              "The original 100 kb seed plan and graph evidence rules are preserved.")
    if adaptive:
        st.caption("Adaptive discovery: 10 kb depth screen → structurally linked fine seeds → "
                   "bounded region expansion. This may take longer than standard discovery.")
    with st.expander("Discovery and reconstruction bounds"):
        st.caption("100 kb autosomal windows · primary alignments MAPQ ≥20 · threshold = maximum of 3× depth and 5× autosomal median · minimum seed 200 kb · 100 kb flanks.")
        st.caption("Whole padded seeds are selected by depth rank, up to 8 merged regions and 5 Mb combined. Omitted seeds remain visible. Junction support and bounded search use the regional engine defaults (at least 2 read keys for variant links; 12 fragment occurrences; at most 3 per segment; up to 300 candidates and 100,000 transition attempts).")
        if adaptive:
            st.caption("Fine seeds use the same depth threshold; require ≥2 distinct linked read keys "
                       "for consideration, with 20 kb flanks. Original selected regions are retained "
                       "within the same 8-region / 5 Mb combined budget. Seed linkage is not an accepted junction.")
        st.caption(METHOD+". No absolute copy-number calibration or mappability correction.")
        tolerance=st.number_input("Breakpoint clustering tolerance (bp)",0,MAX_BREAKPOINT_TOLERANCE_BP,0,
            key="automatic_breakpoint_tolerance",
            help="0 preserves exact mode. A positive value groups same-orientation nearby observed pairs before counting distinct reads. Experimental; nearby events may be distinct.")
    settings=EvidenceSettings(breakpoint_tolerance_bp=int(tolerance))
    token=hashlib.sha256(repr((path,sample,assembly,confirmed,settings,adaptive)).encode()).hexdigest()
    old=st.session_state.get(_SNAPSHOT)
    if old and old["token"]!=token:
        st.session_state.pop(_SNAPSHOT,None)
    if st.button("Discover and reconstruct candidates",type="primary",key="automatic_run",
                 disabled=not (path.strip() and sample.strip() and confirmed)):
        st.session_state.pop(_SNAPSHOT,None)
        status=st.empty()
        bar=status if adaptive else status.progress(0,text="Checking indexed BAM…")
        if adaptive:
            status.info("Checking indexed BAM…")
        def progress(done,total,chrom):
            bar.progress(done/total,text=f"Scanning {chrom} ({done+1}/{total})" if chrom else "Autosomal depth scan complete")
        try:
            with st.spinner("Scanning autosomal depth. Large BAM files may take time; keep this local session open."):
                if adaptive:
                    def adaptive_progress(message):
                        status.info(message)
                    discovery,fine_text=discover_adaptive_bam(
                        path,sample=sample,assembly=assembly,confirmed=confirmed,progress=adaptive_progress)
                    status.success("Adaptive depth and linkage screen complete")
                else:
                    discovery=discover_bam(path,sample=sample,assembly=assembly,confirmed=confirmed,progress=progress)
                    fine_text=None
            # Keep completed discovery even if the bounded graph phase cannot run.
            snapshot=dict(token=token,discovery=discovery,report=None,error=None,
                          adaptive=adaptive,fine_depth_text=fine_text)
            st.session_state[_SNAPSHOT]=snapshot
            try:
                with st.spinner("Constructing the bounded regional graph and exploring circular walks…"):
                    engine=reconstruct_adaptive_discovered if adaptive else reconstruct_discovered
                    snapshot["report"]=engine(discovery,settings=settings)
            except (OSError,ValueError,TypeError,KeyError,RuntimeError,ImportError) as exc:
                snapshot["error"]=str(exc)
            st.session_state[_SNAPSHOT]=snapshot
        except (OSError,ValueError,TypeError,KeyError,RuntimeError,ImportError) as exc:
            st.error(f"Automatic depth discovery failed: {exc}")
        finally:
            status.empty()
    snap=st.session_state.get(_SNAPSHOT)
    if not snap or snap["token"]!=token:
        return
    raw=snap["discovery"]
    is_adaptive=snap.get("adaptive",False)
    d=raw["coarse_discovery"] if is_adaptive else raw
    source=raw["source"]
    plan=raw["plan"]
    if not _same_inputs(source["input_stamps"]):
        st.session_state.pop(_SNAPSHOT,None)
        st.warning("BAM or index changed since discovery. Rerun to obtain a new snapshot.")
        return
    a,b,c=st.columns(3)
    a.metric("Discovered coarse regions" if is_adaptive else "Discovered regions",len(d["discovered_regions"]))
    b.metric("Autosomal median primary depth",f"{d['median_primary_depth']:.3f}×")
    c.metric("Selected reference span",f"{plan['combined_span_bp']:,} bp")
    st.caption(f"{d['n_windows']:,} primary-depth windows · threshold {d['threshold']:.3f}× · 0-based half-open coordinates")
    if d["median_primary_depth"]==0:
        st.warning("Median autosomal depth is zero; relative fold is unavailable. The absolute depth threshold alone was used.")
    if d["plan"]["n_omitted_seeds"]:
        st.warning(f"{d['plan']['n_omitted_seeds']} seed(s) omitted by the reconstruction budget. Other graph solutions may exist.")
    if d["discovered_regions"]:
        if is_adaptive:
            st.write("Original coarse seed decisions")
        st.dataframe(pd.DataFrame(d["plan"]["seed_decisions"]),hide_index=True)
    else:
        st.info("No amplified-region seed met these screening thresholds. No reconstruction was run; this is not evidence of ecDNA absence.")
    if is_adaptive:
        _show_adaptive_discovery(raw)
    if st.checkbox("Show autosomal depth profile",key="automatic_depth_profile_"+token):
        if is_adaptive:
            st.caption("100 kb aggregated primary-depth profile; fine seed details are shown separately.")
        st.plotly_chart(_depth_figure(d),use_container_width=True,config=dict(displaylogo=False,toImageButtonOptions=dict(format="svg",filename="genomeloom_autosomal_depth")),key="automatic_depth_plot_"+token)
    with st.expander("Selected padded region coordinates and provenance"):
        st.json({"source":source,"settings":raw["settings"],"regions":plan["regions"]})
    filename="genomeloom_adaptive_discovery.json" if is_adaptive else "genomeloom_automatic_discovery.json"
    st.download_button("Download complete discovery snapshot (JSON)",_json(raw),filename,mime="application/json",key="automatic_discovery_download_"+token)
    if is_adaptive:
        st.download_button("Download fine-scale depth windows (TSV)",snap["fine_depth_text"],
                           "genomeloom_depth_10kb.tsv",mime="text/tab-separated-values",
                           key="automatic_fine_depth_download_"+token)
    if snap["error"]:
        st.error("Discovery completed, but bounded graph reconstruction failed: "+snap["error"])
        st.caption("Discovery results remain available. Use manual regional reconstruction for a smaller subset; no partial graph is reported.")
    elif snap["report"] is not None:
        report=snap["report"]
        ev=report["bam_evidence"]
        st.subheader("GenomeLoom-generated candidates")
        if is_adaptive:
            selected=[s for s in plan["seed_decisions"] if s["status"]=="Selected"]
            overlapping=sum(any(
                f["chromosome"]==s["chrom"] and f["start0"]<s["end0"] and s["start0"]<f["end0"]
                for f in c["fragments"] for s in selected)
                for c in report["candidates"])
            st.metric("Candidates overlapping selected fine seed cores",overlapping)
            st.caption("Overlap is a geometric observation, not proof of a specific junction or physical ecDNA.")
        a,b,c=st.columns(3)
        a.metric("Fetched records",ev["diagnostics"].get("fetched_records",0))
        b.metric("Accepted variant links",ev["diagnostics"].get("accepted_variant_links",0))
        c.metric("Ordered constraints",len(ev["chain_evidence"]))
        if "breakpoint_clustering" in ev:
            st.caption(f"Experimental breakpoint clustering · {ev['breakpoint_clustering']['tolerance_bp']} bp endpoint span")
        with st.expander("Graph evidence"):
            if "breakpoint_clustering" in ev:
                from genomeloom.bam_reconstruction_view import show_cluster_summary
                show_cluster_summary(ev)
            for label,key in (("Segment alignment depth","segment_depth"),("Accepted junctions","junction_evidence"),
                              ("Below-threshold variants","below_threshold_variant_links"),("Ordered constraints","chain_evidence")):
                st.write(label)
                if ev[key]:
                    st.dataframe(pd.DataFrame(ev[key]),hide_index=True)
                else:
                    st.caption("No records.")
        render_results(report,"automatic_"+token)
        from genomeloom.relative_dosage_view import show_relative_dosage
        if is_adaptive:
            st.caption("Relative dosage uses the original 100 kb autosomal baseline and matched-filter depth "
                       "measured on the expanded graph segments.")
        show_relative_dosage(report,token)
    elif d["discovered_regions"]:
        st.warning("No seeds fit the reconstruction budget. Discovery only; choose smaller regions in manual analysis.")
    st.caption(ADAPTIVE_SCOPE if is_adaptive else SCOPE)
