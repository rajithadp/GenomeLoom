"""Read-only comparison of selected externally reported paths."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import pandas as pd
import streamlit as st

from genomeloom.amplicons import parse_cycles
from genomeloom.architecture_compare import build_comparison, SCOPE
from genomeloom.path_annotations import ORIGINS

DEMO_A = """Segment 1 chr8 100 199
Segment 2 chr11 300 349
Cycle=1;Copy_count=3;Segments=1+,2-
"""
DEMO_B = """Segment 8 chr8 101 150
Segment 9 chr8 151 200
Segment 10 chr11 301 350
Cycle=1;Copy_count=6;Segments=8-,10+,9-
Cycle=2;Copy_count=2;Segments=8-,10+,9-,10+
"""
_MAX_BYTES=20*1024*1024
_CALLERS=("AmpliconArchitect","CoRAL","Other AA-compatible caller")


def _external(label):
    mode=st.radio(f"Input {label} source",["Local file","Upload file"],horizontal=True,key=f"arch_{label}_source")
    if mode=="Local file":
        name=st.text_input(f"Input {label} cycles path",key=f"arch_{label}_local")
        if not name.strip():
            return None
        path=Path(name.strip()).expanduser()
        with path.open("rb") as h:
            raw=h.read(_MAX_BYTES+1)
        file=path.name
    else:
        uploaded=st.file_uploader(f"Input {label} compatible cycles file",type=["txt","cycles"],key=f"arch_{label}_upload")
        if uploaded is None:
            return None
        if uploaded.size>_MAX_BYTES:
            raise ValueError(f"Input {label} exceeds 20 MiB.")
        raw=uploaded.getvalue()
        file=uploaded.name
    if len(raw)>_MAX_BYTES:
        raise ValueError(f"Input {label} exceeds 20 MiB.")
    caller=st.selectbox(f"Input {label} caller",_CALLERS,index=None,key=f"arch_{label}_caller")
    assembly=st.selectbox(f"Input {label} reference assembly",["GRCh37","GRCh38"],index=None,key=f"arch_{label}_assembly")
    origin=st.selectbox(f"Input {label} original coordinate origin",ORIGINS,index=None,key=f"arch_{label}_origin")
    sample=st.text_input(f"Input {label} sample",key=f"arch_{label}_sample")
    return dict(text=raw.decode("utf-8-sig"),file=file,caller=caller,assembly=assembly,
                origin=origin,sample=sample,raw_sha256=hashlib.sha256(raw).hexdigest())


def _pick(data,label,exclude_default=None):
    parsed=parse_cycles(data["text"],source=data["caller"] or "Unspecified",
                        assembly=data["assembly"] or "Unspecified")
    paths={p.id:p for p in parsed.paths}
    if not paths:
        st.info(f"Input {label} reports no paths; comparison unavailable.")
        return None
    ids=list(paths)
    default=next((x for x in ids if x!=exclude_default),ids[0])
    return st.selectbox(f"Input {label} path",ids,index=ids.index(default),
                        format_func=lambda i:f"Path {i} · {'Cyclic' if paths[i].circular else 'Linear'} · {paths[i].length_bp:,} bp",
                        key=f"arch_{label}_path")


def _detail(r):
    m=r["metrics"]
    if m["exact_normalized_traversal"]:
        st.success("Exact normalized reference traversal match")
    else:
        st.info("Different normalized reported traversals")
    st.caption("Comparison permits whole-path reversal and, for cycles, rotation. Only uninterrupted collinear "
               "reference fragments merge. Copy-count estimates are not used in matching.")
    a,b,c=st.columns(3)
    a.metric("Shared unique reference",f'{m["shared_unique_reference_bp"]:,} bp')
    b.metric("Reference overlap (Jaccard)",f'{m["unique_reference_jaccard"]:.1%}')
    c.metric("Multiplicity overlap (Jaccard)",f'{m["multiplicity_jaccard"]:.1%}')
    a,b,c=st.columns(3)
    a.metric("Shared oriented junctions",m["shared_unique_junctions"])
    b.metric("Shared junction occurrences",m["shared_junction_occurrences"])
    c.metric("Topology","Same" if m["same_reported_topology"] else "Different")
    st.caption("Coverage metrics ignore traversal direction and order. The oriented junction multiset retains repeats "
               "but cannot resolve all order ambiguities. Exact traversal comparison tests order separately.")
    rows=[("Reported topology",r["path_A"]["topology"],r["path_B"]["topology"]),
          ("Reported copy count",r["path_A"]["reported_copy_count"],r["path_B"]["reported_copy_count"])]
    for key,label in (("traversal_bp","Traversal length (bp)"),("unique_reference_bp","Unique reference bp"),
                      ("only_reference_bp","Exclusive reference bp"),("excess_multiplicity_bp","Excess traversal multiplicity bp"),
                      ("normalized_blocks","Normalized blocks"),("unique_junctions","Distinct oriented junctions"),
                      ("junction_occurrences","Junction occurrences")):
        rows.append((label,m["A_"+key],m["B_"+key]))
    st.dataframe(pd.DataFrame([(k,str(a),str(b)) for k,a,b in rows],columns=["Measure","Path A","Path B"]),hide_index=True)
    st.caption("Caller-reported copy counts may use different estimation or normalization methods; no copy-count equivalence is asserted.")
    with st.expander("Canonical path traversals",expanded=True):
        st.caption("0-based half-open reference intervals, canonical direction and cycle start for comparison only.")
        left,right=st.columns(2)
        for label,col in (("A",left),("B",right)):
            col.markdown(f"**Path {label}**")
            frame=pd.DataFrame(r[f"path_{label}"]["canonical_blocks"])
            frame.insert(0,"order",range(1,len(frame)+1))
            col.dataframe(frame,hide_index=True)
    with st.expander("Reference multiplicity partition"):
        st.caption("Non-overlapping reference spans with constant occurrence counts in both paths.")
        st.dataframe(pd.DataFrame(r["reference_multiplicity"]),hide_index=True)
    with st.expander("Oriented junction comparison"):
        st.caption("0-based interbase positions. Retained side R means sequence to the right of that boundary and L "
                   "means sequence to the left. Endpoints are unordered; only non-collinear internal joins are "
                   "included, including a non-collinear circular closure once.")
        if r["oriented_junctions"]:
            st.dataframe(pd.DataFrame(r["oriented_junctions"]),hide_index=True)
        else:
            st.caption("Neither normalized path contains an internal non-collinear junction.")
    st.download_button("Download architecture comparison (JSON)",json.dumps(r,allow_nan=False,indent=2),
                       "genomeloom_architecture_comparison.json",mime="application/json",key="arch_download")


def show_architecture_comparison(project=None,selected_path_id=None):
    st.subheader("Architecture comparison")
    scope=st.radio("Comparison scope",["Selected paths","Entire path inventories"],horizontal=True,key="architecture_scope")
    if scope=="Entire path inventories":
        from genomeloom.architecture_reconcile_view import show_reconciliation
        show_reconciliation(project,selected_path_id)
        return
    st.caption(SCOPE)
    try:
        if project:
            a=dict(text=project["cycles_text"],file=project["cycles_name"],caller="AA-compatible (loaded project)",
                   origin=project["origin"],assembly=project["assembly"],sample=project["sample"],
                   raw_sha256=project["cycles_sha256"])
            st.caption(f"Path A uses selected project: {a['file']} · {a['sample']} · {a['assembly']}")
            if selected_path_id is None:
                st.info("The loaded project reports no selectable path.")
                return
            if a["origin"] not in ORIGINS:
                st.warning("An original coordinate origin is required. Clear and reload the project with a declared origin.")
                return
            mode=st.radio("Comparison input B",["Another path in this project","External compatible cycles file"],
                          key="arch_project_mode",horizontal=True)
            confirmed=mode=="Another path in this project"
            b=a.copy() if confirmed else _external("B")
            if b is None:
                return
            aid=selected_path_id
        else:
            demo=st.radio("Comparison inputs",["Synthetic demonstration","Two external compatible cycles files"],
                          horizontal=True,key="arch_input_mode")=="Synthetic demonstration"
            if demo:
                st.info("Invented data: B path 1 is equivalent to A after reversal, rotation, origin conversion and collinear merging. B path 2 contains an additional traversal.")
                common=dict(caller="Invented",assembly="Synthetic",sample="Invented comparison",raw_sha256=None)
                a=dict(common,text=DEMO_A,file="invented_A.txt",origin=ORIGINS[0])
                b=dict(common,text=DEMO_B,file="invented_B.txt",origin=ORIGINS[1])
            else:
                a=_external("A")
                b=_external("B")
                if a is None or b is None:
                    return
            aid=_pick(a,"A")
            if aid is None:
                return
            confirmed=demo
        bid=_pick(b,"B",exclude_default=aid if project and confirmed else None)
        if bid is None:
            return
        if not confirmed:
            if any(not x[k] for x in (a,b) for k in ("caller","assembly","origin","sample")):
                st.info("Complete both sample, caller, assembly and original coordinate declarations.")
                return
            key=hashlib.sha256(json.dumps([{k:v for k,v in x.items() if k!="text"} for x in (a,b)],sort_keys=True).encode()).hexdigest()
            confirmed=st.checkbox("Confirm both inputs refer to the same sample and reference assembly, and their original coordinate conventions are correct",
                                  key="arch_confirm_"+key)
            if not confirmed:
                return
        r=build_comparison(a["text"],b["text"],path_a_id=aid,path_b_id=bid,
                           caller_a=a["caller"],caller_b=b["caller"],file_a=a["file"],file_b=b["file"],
                           origin_a=a["origin"],origin_b=b["origin"],assembly_a=a["assembly"],assembly_b=b["assembly"],
                           sample_a=a["sample"],sample_b=b["sample"],confirmed=confirmed,
                           raw_sha256_a=a["raw_sha256"],raw_sha256_b=b["raw_sha256"])
    except (OSError,ValueError,UnicodeError) as exc:
        st.error(f"Cannot compare reported architectures: {exc}")
        return
    _detail(r)
