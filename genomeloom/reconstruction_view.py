"""Independent regional BAM or prepared-graph reconstruction UI."""
from __future__ import annotations

import csv
import hashlib
import io
import json

import pandas as pd
import streamlit as st

from genomeloom.reconstruction_engine import (
    METHOD, SCOPE, MAX_GRAPH_BYTES, SearchLimits, demo_graph, reconstruct_bytes,
)
from genomeloom.reconstruction_plot import make_generated_candidate_figure
from genomeloom.topology_style import topology_plot_config

_SNAPSHOT="independent_reconstruction_result"
_DEMO=json.dumps(demo_graph(),indent=2).encode("utf-8")


def _tsv(candidate):
    rows=candidate["fragments"]
    f=io.StringIO()
    w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return f.getvalue()


def _results(report,token):
    status=report["search"]["status"]
    if status=="Truncated":
        st.warning("Computational search limit reached. The inventory is partial; other candidates may exist.")
    else:
        st.success("Search completed within the selected length and multiplicity bounds.")
    a,b,c=st.columns(3)
    a.metric("Generated candidates",report["n_candidates"])
    b.metric("Graph segments",report["input_counts"]["segments"])
    c.metric("Graph junctions",report["input_counts"]["junctions"])
    is_bam="bam_evidence" in report
    st.caption("Ordered chains are distinct actual-record-derived graph constraints; separate read-key support is available in BAM graph evidence." if is_bam else "Ordered chains are supplied graph-walk constraints, not sequencing reads verified by GenomeLoom.")
    if not report["candidates"]:
        st.info("No circular candidate was generated within these bounds. This is not evidence of ecDNA absence.")
    else:
        candidates={c["id"]:c for c in report["candidates"]}
        cid=st.selectbox("Generated candidate",list(candidates),format_func=lambda key:
            f'{key} · {candidates[key]["traversal_length_bp"]:,} bp · {candidates[key]["fragment_occurrences"]} fragments',
            key="independent_candidate_"+token)
        path=candidates[cid]
        a,b,c=st.columns(3)
        a.metric("Traversal length",f'{path["traversal_length_bp"]:,} bp')
        b.metric("Fragment occurrences",path["fragment_occurrences"])
        n=path["chain_compatibility"]["n_matched_chains"]
        c.metric("Compatible graph constraints" if is_bam else "Compatible supplied chains","Not assessed" if n is None else n)
        layout=st.radio("Architecture",["Circular","Linear"],horizontal=True,key="independent_layout_"+token)
        show_labels=st.checkbox("Show all fragment labels",value=True,key="independent_all_labels_"+token,
                                help="Use displaced labels and leader lines; fragment widths stay proportional.")
        identity_title=st.checkbox("Include sample and candidate ID in figure title",value=True,
                                   key="independent_identity_title_"+token)
        from genomeloom.candidate_annotation_view import candidate_gene_track
        gene_pieces=candidate_gene_track(path,report["source_graph"]["assembly"],token)
        graph=report["source_graph"]
        invented_kind=("Invented BAM" if is_bam else "Invented graph") if graph["assembly"]=="Synthetic" else None
        fig=make_generated_candidate_figure(path,circular=layout=="Circular",
                                            gene_pieces=gene_pieces,show_all_labels=show_labels,
                                            title_sample=graph["sample"] if identity_title else None,
                                            title_assembly=graph["assembly"],
                                            invented_kind=invented_kind)
        config=topology_plot_config()
        config["toImageButtonOptions"]["filename"]="genomeloom_generated_candidate"
        st.plotly_chart(fig,use_container_width=True,config=config,key="independent_plot_"+token)
        st.caption("Colors identify source chromosomes. The separate strand track distinguishes forward and reverse fragments; diamonds mark variant junctions. The linear view unwraps the same closed walk. Neither view confirms a physical ecDNA molecule.")
        with st.expander("Fragments and junctions"):
            st.dataframe(pd.DataFrame(path["fragments"]),hide_index=True)
            st.download_button("Download generated fragments (TSV)",_tsv(path),
                "genomeloom_generated_fragments.tsv",mime="text/tab-separated-values",key="independent_tsv_"+token)
        with st.expander("Declared dosage capacities"):
            capacity=path["capacity"]
            v=capacity["known_capacity_ceiling"]
            st.metric("Known capacity ceiling","Not supplied" if v is None else f"{v:.6g}")
            st.caption(capacity["status"]+" · "+capacity["scope"])
            if capacity["known"] or capacity["missing"]:
                st.dataframe(pd.DataFrame(capacity["known"]+capacity["missing"]),hide_index=True)
        with st.expander("All generated candidates"):
            st.dataframe(pd.DataFrame([
                dict(candidate=x["id"],length_bp=x["traversal_length_bp"],
                     occurrences=x["fragment_occurrences"],compatible_chains=x["chain_compatibility"]["n_matched_chains"],
                     capacity_ceiling=x["capacity"]["known_capacity_ceiling"])
                for x in report["candidates"]]),hide_index=True)
            st.caption("Display order uses compatible chain count, fragment occurrence count and stable ID; not a confidence score.")
    with st.expander("Ordered-chain compatibility"):
        st.caption(report["chain_comparison"]["scope"])
        if report["chain_comparison"]["assignments"]:
            st.dataframe(pd.DataFrame(report["chain_comparison"]["assignments"]),hide_index=True)
        else:
            st.caption("No supplied chains.")
    with st.expander("Search and source provenance"):
        st.json({k:report[k] for k in ("method","graph_sha256","source_raw_sha256","limits","search")})
    st.download_button("Download generated candidate report (JSON)",json.dumps(report,indent=2,allow_nan=False),
        "genomeloom_generated_candidates.json",mime="application/json",key="independent_json_"+token)
    from genomeloom.topology_competition_view import show_topology_competition
    show_topology_competition(report,token)
    st.caption(report["scope"] if is_bam else SCOPE)


def show_reconstruction():
    st.subheader("GenomeLoom reconstruction — experimental")
    st.caption(METHOD)
    st.caption("GenomeLoom generates bounded circular graph candidates without running an external caller.")
    input_mode=st.radio("Graph input",["Invented example","Build from indexed BAM","Upload graph JSON"],
                        horizontal=True,key="independent_input_mode")
    if input_mode=="Build from indexed BAM":
        from genomeloom.bam_reconstruction_view import show_bam_reconstruction
        show_bam_reconstruction(_results)
        return
    st.warning("Prepared-graph mode does not infer a graph from sequencing. Candidate geometry is not proof of physical ecDNA.")
    if input_mode=="Invented example":
        raw=_DEMO
        st.info("Invented graph and chain constraints for software demonstration only.")
    else:
        upload=st.file_uploader("Prepared GenomeLoom graph JSON (maximum 1 MiB)",type=["json"],key="independent_upload")
        if upload is None:
            raw=None
        elif upload.size>MAX_GRAPH_BYTES:
            st.error("Graph file exceeds 1 MiB.")
            raw=None
        else:
            raw=upload.getvalue()
    st.download_button("Download example graph JSON",_DEMO,"genomeloom_example_graph.json",
                       mime="application/json",key="independent_template")
    with st.expander("Search bounds"):
        a,b=st.columns(2)
        n=a.number_input("Maximum fragment occurrences",1,32,4,1,key="independent_max_occurrences")
        repeat=b.number_input("Maximum occurrences per segment",1,6,2,1,key="independent_max_repeat")
        a,b=st.columns(2)
        cap=a.number_input("Maximum candidates",1,500,300,1,key="independent_max_candidates")
        budget=b.number_input("Maximum graph transition attempts",1,200000,100000,1000,key="independent_max_steps")
        st.caption("Repeated nonperiodic walks are retained. Exact periodic repetitions are represented by their primitive circle. "
                   "Bounds limit the search and may exclude true structures.")
    limits=SearchLimits(int(n),int(repeat),int(cap),int(budget))
    token=hashlib.sha256(raw+repr(limits).encode()).hexdigest() if raw is not None else None
    if st.session_state.get(_SNAPSHOT,{}).get("token")!=token:
        st.session_state.pop(_SNAPSHOT,None)
    if st.button("Generate circular candidates",type="primary",disabled=raw is None,key="independent_reconstruct"):
        st.session_state.pop(_SNAPSHOT,None)
        try:
            with st.spinner("Exploring bounded oriented graph walks…"):
                report=reconstruct_bytes(raw,limits)
            st.session_state[_SNAPSHOT]=dict(token=token,report=report)
        except (ValueError,TypeError,KeyError,RecursionError) as exc:
            st.error(f"Cannot reconstruct declared graph: {exc}")
    snapshot=st.session_state.get(_SNAPSHOT)
    if snapshot and snapshot["token"]==token:
        _results(snapshot["report"],token)
