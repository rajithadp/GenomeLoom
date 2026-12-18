"""Path-relative gene and candidate regulatory interval inspection."""
from __future__ import annotations

import gzip
import io
from pathlib import Path

import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from genomeloom.visual_style import chromosome_palette, TRACK_COLORS, REVERSE_OUTLINE, PLOT_BACKGROUND, CN_BASELINE, plot_style
from genomeloom.path_annotations import ORIGINS, parse_features, project_features

DEMO_GTF = """chr11\tdemo\tgene\t1010000\t1060000\t.\t+\t.\tgene_id "DEMO_G1"; gene_name "Demo gene A";
chr11\tdemo\tgene\t1220000\t1260000\t.\t-\t.\tgene_id "DEMO_G2"; gene_name "Demo gene B";
chr8\tdemo\tgene\t1995000\t2030000\t.\t+\t.\tgene_id "DEMO_G3"; gene_name "Demo gene C (partial)";
"""
DEMO_BED = """chr11\t1030000\t1031000\tDemo cCRE 1\t0\t.
chr11\t1240000\t1241000\tDemo cCRE 2\t0\t.
chr8\t2140000\t2170000\tDemo interval (partial)\t0\t.
"""


@st.cache_data(show_spinner=False)
def _load_local(filename, size, mtime_ns, fmt, track):
    opener = gzip.open if filename.lower().endswith(".gz") else open
    with opener(filename,"rt",encoding="utf-8-sig") as f:
        return parse_features(f,fmt,track)


@st.cache_data(show_spinner=False)
def _load_upload(raw, name, fmt, track):
    raw_file = io.BytesIO(raw)
    stream = gzip.GzipFile(fileobj=raw_file) if name.lower().endswith(".gz") else raw_file
    with io.TextIOWrapper(stream,encoding="utf-8-sig") as f:
        return parse_features(f,fmt,track)


def _track_input(track, fmt):
    key = "annot_"+track.lower().replace(" ","_")
    choice = st.radio(f"{track} ({fmt})", ["None", "Local file", "Upload file"],
                      horizontal=True, key=key+"_mode")
    if choice=="None":
        return (), "", False
    if choice=="Local file":
        filename = st.text_input(f"{track} file path", key=key+"_local").strip()
        if not filename:
            return (), "", True
        path = Path(filename).expanduser().resolve()
        stat = path.stat()
        return _load_local(str(path),stat.st_size,stat.st_mtime_ns,fmt,track), str(path), False
    upload = st.file_uploader(f"Upload {track}", type=[fmt.lower(),"gz","txt"],key=key+"_upload")
    if upload is None:
        return (), "", True
    return _load_upload(upload.getvalue(),upload.name,fmt,track),upload.name,False


def make_annotation_figure(fragments, pieces, circular):
    """Linearized path plot; proportional spans and unambiguous hover coordinates."""
    fig = go.Figure()
    palette = chromosome_palette(r["chrom"] for r in fragments)
    seen = set()
    for r in fragments:
        start,end = r["path_start0"],r["path_end0"]
        chrom = r["chrom"]
        fig.add_trace(go.Bar(x=[end-start],base=[start],y=[0],orientation="h",
                             name=chrom,legendgroup=chrom,showlegend=chrom not in seen,
                             marker=dict(color=palette[chrom],line=dict(color=REVERSE_OUTLINE if r["orientation"]=="-" else PLOT_BACKGROUND,width=1)),
                             width=.72,text=[f'{r["fragment_order"]}: S{r["segment_id"]}{r["orientation"]}'],
                             textposition="inside",hovertemplate=(
                                 f'Fragment {r["fragment_order"]} · S{r["segment_id"]}{r["orientation"]}'
                                 f'<br>{chrom}:{r["reference_start0"]:,}–{r["reference_end0"]:,} (0-based half-open)'
                                 f'<br>Path [{start:,}, {end:,})<extra></extra>')))
        seen.add(chrom)

    # Pack overlapping intervals onto distinct lanes per track.
    tickvals,ticktext = [0],["Fragments"]
    lane_base = 1
    for track in sorted({p["track"] for p in pieces}):
        rows = sorted((p for p in pieces if p["track"]==track),
                      key=lambda p:(p["path_start0"],p["path_end0"],p["record_key"]))
        ends=[]
        lane_rows=[]
        for p in rows:
            a,b=p["path_start0"],p["path_end0"]
            lane=next((i for i,last in enumerate(ends) if last<=a),len(ends))
            if lane==len(ends):
                ends.append(b)
            else:
                ends[lane]=b
            lane_rows.append((lane_base+lane,p))
        for full in (True,False):
            group = [(l,p) for l,p in lane_rows if p["complete_in_one_fragment"]==full]
            if not group:
                continue
            pp=[p for _,p in group]
            custom=[[p["feature_name"],p["feature_id"],p["chrom"],p["overlap_start0"],p["overlap_end0"],
                     p["projected_strand"],p["fragment_order"],p["path_start0"],p["path_end0"]] for p in pp]
            fig.add_trace(go.Bar(
                x=[p["path_end0"]-p["path_start0"] for p in pp],
                base=[p["path_start0"] for p in pp],y=[l for l,_ in group],orientation="h",
                width=.65, name=f"{track} — {'whole in fragment' if full else 'partial piece'}",
                marker_color=TRACK_COLORS.get(track,TRACK_COLORS["Regulatory intervals"]),
                marker_pattern_shape="" if full else "/",customdata=custom,
                text=[p["feature_name"] for p in pp],textposition="inside",
                hovertemplate=("%{customdata[0]} (%{customdata[1]})<br>Fragment %{customdata[6]}"
                               "<br>%{customdata[2]}:[%{customdata[3]}, %{customdata[4]})"
                               "<br>Path [%{customdata[7]}, %{customdata[8]})"
                               "<br>Projected strand %{customdata[5]}<extra></extra>")))
        tickvals.append(lane_base)
        ticktext.append(track)
        lane_base += len(ends)+1
    for r in fragments[:-1]:
        fig.add_vline(x=r["path_end0"],line_dash="dot",line_color=CN_BASELINE,opacity=.45)
    fig.update_layout(
        **plot_style(),
        barmode="overlay", height=min(1450,max(470,265+38*lane_base)),
        xaxis=dict(title="Position along reported path (bp; 0-based half-open)",range=[0,fragments[-1]["path_end0"]]),
        yaxis=dict(tickmode="array",tickvals=tickvals,ticktext=ticktext,range=[lane_base-.2,-.8]),
        legend=dict(orientation="h", xref="container", x=0.04, xanchor="left",
                    yref="container", y=0.025, yanchor="bottom"),
        margin=dict(l=20,r=20,t=40,b=150),
        title="Linearized reported cyclic path (closure at both ends)" if circular else "Reported linear path")
    return fig


def _download(label, frame, filename, metadata, key):
    export=frame.assign(**metadata)
    st.download_button(label,export.to_csv(sep="\t",index=False),filename,mime="text/tab-separated-values",key=key)


def show_annotation_explorer(path, assembly, cycles_filename, caller, project=None):
    st.subheader("Path annotations")
    st.caption("Project gene spans and regulatory intervals onto the selected ordered path. "
               "Coverage and orientation describe reported sequence only, not gene integrity, "
               "functional regulation, or physical ecDNA.")
    if assembly=="Synthetic":
        genes=parse_features(io.StringIO(DEMO_GTF),"GTF","Genes")
        regulatory=parse_features(io.StringIO(DEMO_BED),"BED","Regulatory intervals")
        genes_name,reg_name="synthetic_genes.gtf","synthetic_intervals.bed"
        annotation_assembly,origin="Synthetic","1-based inclusive"
        st.info("Invented features for software testing; cycles coordinates are declared 1-based inclusive.")
    else:
        if assembly not in {"GRCh37","GRCh38"}:
            st.warning("Choose an explicit GRCh37 or GRCh38 reference assembly for the cycles file above. "
                       "Annotation projection is disabled for unspecified or other assemblies.")
            return
        if project:
            origin = project["origin"] or "Select origin"
            st.caption("Loaded project AA origin: " + origin)
        else:
            origin=st.selectbox("Cycles coordinate origin",["Select origin",*ORIGINS],key="annot_origin")
        annotation_assembly=st.selectbox("Annotation reference assembly",
                                         ["Unspecified","GRCh37","GRCh38"],key="annot_assembly")
        st.caption("Confirm both annotation sources use the same exact reference as the reconstruction. "
                   "GenomeLoom does not infer a build or chromosome aliases, verify assembly labels, or perform liftover. "
                   "GTF gene rows use 1-based closed coordinates; BED intervals use 0-based half-open coordinates.")
        if origin=="Select origin" or annotation_assembly!=assembly:
            st.warning("Projection requires a declared cycles coordinate origin and matching assembly.")
            return
        if not st.checkbox("I verified the cycles coordinate origin and both annotation references",
                           key="annot_confirm_reference"):
            return
        try:
            genes,genes_name,pending_g=_track_input("Genes","GTF")
            regulatory,reg_name,pending_r=_track_input("Regulatory intervals","BED")
            if pending_g or pending_r:
                return
        except (ValueError,OSError,UnicodeError,EOFError) as exc:
            st.error(f"Cannot read annotation: {exc}")
            return
        if not genes and not regulatory:
            st.info("Select at least one annotation file. GTF gene rows and BED3+ intervals are supported, including gzip files. BED blocks are not interpreted.")
            return
    try:
        fragments,pieces,summaries=project_features(
            path,genes+regulatory,origin=origin,path_assembly=assembly,annotation_assembly=annotation_assembly)
    except ValueError as exc:
        st.error(f"Cannot project annotations: {exc}")
        return
    features=genes+regulatory
    chroms={p["chrom"] for p in fragments}
    if not chroms.intersection(f.chrom for f in features):
        st.warning("No exact chromosome names match the selected path. Check chromosome naming and reference; aliases are not guessed.")
    a,b,c,d=st.columns(4)
    a.metric("Gene records overlapping",sum(s["track"]=="Genes" for s in summaries))
    b.metric("Regulatory records overlapping",sum(s["track"]=="Regulatory intervals" for s in summaries))
    c.metric("Projected pieces",len(pieces))
    d.metric("Fully covered records",sum(s["full_reference_coverage"] for s in summaries))
    st.caption("A repeated segment produces separate projected pieces. Per-record unique reference "
               "coverage is capped at 100%; occurrence length counts repeats. Full reference coverage "
               "across pieces does not establish that a gene is intact or uninterrupted.")
    st.plotly_chart(make_annotation_figure(fragments,pieces,path.circular),use_container_width=True,key="annot_path_plot")
    metadata=dict(cycles_file=cycles_filename,caller=caller,reference_assembly=assembly,
                  cycles_coordinate_origin=origin,annotation_reference_assembly=annotation_assembly,
                  gene_source=genes_name,regulatory_source=reg_name,
                  coordinate_note="Normalized and path columns are 0-based half-open; source raw columns are inclusive")
    st.markdown("**Fragment coordinate map**")
    ff=pd.DataFrame(fragments)
    st.dataframe(ff,hide_index=True)
    _download("Download fragment coordinate map",ff,"annotation_fragment_map.tsv",metadata,"annot_fragments_download")
    if not pieces:
        st.info("No overlapping annotation records under the selected coordinates and exact chromosome names.")
        return
    pp=pd.DataFrame(pieces)
    ss=pd.DataFrame(summaries)
    st.markdown("**Feature summary (one row per input record)**")
    st.dataframe(ss,hide_index=True)
    _download("Download all feature summaries",ss,"annotation_feature_summary.tsv",metadata,"annot_summary_download")
    st.markdown("**Projected feature pieces**")
    options=["All tracks",*sorted({p["track"] for p in pieces})]
    selected=st.selectbox("Track filter",options,key="annot_filter")
    search=st.text_input("Filter feature name or ID",key="annot_search").strip()
    visible=pp if selected=="All tracks" else pp[pp["track"]==selected]
    if search:
        visible=visible[visible["feature_name"].str.contains(search,case=False,regex=False)
                        | visible["feature_id"].str.contains(search,case=False,regex=False)]
    st.dataframe(visible,hide_index=True)
    _download("Download all projected pieces",pp,"annotation_projected_pieces.tsv",metadata,"annot_pieces_download")
