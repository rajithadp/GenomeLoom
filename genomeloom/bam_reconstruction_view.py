"""Local opt-in bounded BAM evidence graph and reconstruction UI."""
from __future__ import annotations

import hashlib
import json

import pandas as pd
import streamlit as st

from genomeloom.analysis_job import enabled, _same_inputs
from genomeloom.bam_reconstruction import (
    EvidenceSettings, parse_regions, reconstruct_bam_regions,
)
from genomeloom.reconstruction_engine import SearchLimits
from genomeloom.breakpoint_clustering import MAX_BREAKPOINT_TOLERANCE_BP

_SNAPSHOT="regional_bam_reconstruction_result"


def show_cluster_summary(ev):
    grouping = ev["breakpoint_clustering"]
    st.write("Breakpoint clusters")
    st.caption("Support counts are distinct read keys across original pairs. "
               "The full downloaded report retains each observed pair and its support. "
               "Nearby events may be biologically distinct.")
    rows = []
    for c in grouping["clusters"]:
        rows.append(dict(junction=c["junction_id"], accepted=c["accepted"],
                         boundary_a=":".join(map(str,c["boundary_a"])),
                         boundary_b=":".join(map(str,c["boundary_b"])),
                         distinct_read_keys=c["n_distinct_read_keys"],
                         exact_pairs=c["n_exact_pairs"],
                         read_pair_observations=c["n_read_pair_observations"]))
    if rows:
        st.dataframe(pd.DataFrame(rows),hide_index=True)
    else:
        st.caption("No observed split-alignment pairs.")


def show_bam_reconstruction(render_results):
    st.subheader("Reconstruct from indexed BAM")
    st.caption("Local Oxford Nanopore BAM · selected reference regions")
    if not enabled():
        st.info("Local BAM access is disabled. Start GenomeLoom locally with "
                "GENOMELOOM_ENABLE_ANALYSIS=1 genomeloom --server.address 127.0.0.1. "
                "Do not enable on a shared server.")
        return
    st.warning("Region-guided experimental detection of circular graph candidates; not a whole-genome ecDNA caller. "
               "No calibrated copy number or physical localization.")
    path=st.text_input("Local coordinate-sorted BAM path",key="regional_bam_path")
    a,b=st.columns(2)
    sample=a.text_input("Sample identifier",key="regional_bam_sample",help="Letters, digits, dot, underscore or hyphen.")
    assembly=b.selectbox("Reference assembly",["GRCh38","GRCh37","Synthetic"],key="regional_bam_assembly")
    region_text=st.text_area("Regions (0-based half-open)",placeholder="chr8:1000-1200\nchr11:2000-2100",
                            key="regional_bam_regions",help="One chromosome:start-end per line. Exact BAM contig names. "
                            "Up to 8 disjoint regions, 5 Mb combined. Include all candidate partner regions.")
    with st.expander("Evidence and search settings"):
        a,b=st.columns(2)
        mapq=a.number_input("Minimum MAPQ",0,254,20,key="regional_mapq")
        amin=b.number_input("Minimum matched alignment bases",1,100000,100,key="regional_min_bases")
        a,b=st.columns(2)
        vmin=a.number_input("Minimum variant-junction read keys",1,100,2,key="regional_variant_support")
        anchor=b.number_input("Reference boundary anchor (bp per side)",1,1000,20,key="regional_anchor")
        a,b=st.columns(2)
        gap=a.number_input("Maximum query gap (bp)",0,1000,100,key="regional_gap")
        rmin=b.number_input("Minimum reference-junction read keys",1,100,1,key="regional_reference_support")
        a,b=st.columns(2)
        indel=a.number_input("Maximum internal indel for structural evidence (bp)",0,1000,50,key="regional_indel")
        fetch=b.number_input("Maximum fetched records",1,100000,100000,1000,key="regional_fetch")
        a,b=st.columns(2)
        n=a.number_input("Maximum fragment occurrences",1,32,12,key="regional_max_occurrences")
        repeat=b.number_input("Maximum occurrences per segment",1,6,3,key="regional_max_repeat")
        a,b=st.columns(2)
        cap=a.number_input("Maximum candidates",1,500,300,key="regional_max_candidates")
        budget=b.number_input("Maximum graph transition attempts",1,200000,100000,1000,key="regional_max_steps")
        tolerance=st.number_input("Breakpoint clustering tolerance (bp)",0,MAX_BREAKPOINT_TOLERANCE_BP,0,
            key="regional_breakpoint_tolerance",
            help="0 preserves exact mode. Positive values are experimental and may merge distinct nearby events.")
    settings=EvidenceSettings(int(mapq),int(amin),int(vmin),int(rmin),int(anchor),int(gap),int(indel),int(fetch),
                              breakpoint_tolerance_bp=int(tolerance))
    limits=SearchLimits(int(n),int(repeat),int(cap),int(budget))
    confirmed=st.checkbox("I confirm this indexed BAM contains unpaired ONT genomic reads for the declared sample "
                          "and assembly (or an explicitly invented fixture), and the region coordinates use that reference.",
                          key="regional_bam_confirm")
    token=hashlib.sha256(repr((path,sample,assembly,region_text,settings,limits,confirmed)).encode()).hexdigest()
    if st.session_state.get(_SNAPSHOT,{}).get("token")!=token:
        st.session_state.pop(_SNAPSHOT,None)
    if st.button("Build graph and generate candidates",type="primary",key="regional_bam_run",
                 disabled=not (path.strip() and sample.strip() and region_text.strip() and confirmed)):
        st.session_state.pop(_SNAPSHOT,None)
        try:
            regions=parse_regions(region_text)
            with st.spinner("Reading indexed regions and exploring bounded graph walks…"):
                report=reconstruct_bam_regions(path,regions,sample=sample,assembly=assembly,
                                               confirmed=confirmed,settings=settings,limits=limits)
            st.session_state[_SNAPSHOT]=dict(token=token,report=report)
        except (ValueError,TypeError,KeyError,OSError,RuntimeError) as exc:
            st.error(f"Cannot reconstruct declared BAM regions: {exc}")
    snapshot=st.session_state.get(_SNAPSHOT)
    if not snapshot or snapshot["token"]!=token:
        return
    report=snapshot["report"]
    ev=report["bam_evidence"]
    if not _same_inputs(ev["source"]["input_stamps"]):
        st.session_state.pop(_SNAPSHOT,None)
        st.warning("BAM or index changed since the scan. Rerun to obtain a new snapshot.")
        return
    grouping=ev.get("breakpoint_clustering")
    st.caption(f"BAM-derived graph · experimental {grouping['tolerance_bp']} bp breakpoint clustering"
               if grouping else "BAM-derived graph · exact observed split-alignment boundaries")
    a,b,c=st.columns(3)
    a.metric("Fetched records",ev["diagnostics"].get("fetched_records",0))
    b.metric("Accepted variant links",ev["diagnostics"].get("accepted_variant_links",0))
    c.metric("Ordered constraints",len(ev["chain_evidence"]))
    with st.expander("BAM graph evidence"):
        if grouping:
            show_cluster_summary(ev)
        st.caption("Distinct read keys are (read group, query name). Alignment depth is not copy number.")
        st.write("Segment alignment depth")
        st.dataframe(pd.DataFrame(ev["segment_depth"]),hide_index=True)
        for label,key in (("Accepted junctions","junction_evidence"),
                          ("Below-threshold variants","below_threshold_variant_links"),
                          ("Ordered constraints","chain_evidence")):
            st.write(label)
            if ev[key]:
                st.dataframe(pd.DataFrame(ev[key]),hide_index=True)
            else:
                st.caption("No records.")
        st.json({"source":ev["source"],"settings":ev["settings"],"regions":ev["regions"],
                 "diagnostics":ev["diagnostics"]})
    st.download_button("Download generated graph (JSON)",json.dumps(ev["graph"],indent=2,allow_nan=False),
                       "genomeloom_bam_graph.json",mime="application/json",key="regional_graph_download")
    render_results(report,token)
    st.caption(ev["scope"])
