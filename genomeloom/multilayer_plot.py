"""One exact path-coordinate axis for report-derived genomic and junction layers."""
from __future__ import annotations

from collections import defaultdict
from html import escape
import heapq

import plotly.graph_objects as go

from genomeloom.multilayer_data import LAYERS

_MAX_MARKS = 20000
_MAX_LANES = 65
_CHROM_COLORS = ("#386f88","#2b8779","#8a6dac","#bc7953","#5c81b9","#7b8b98",
                 "#bf9465","#597b62","#a86085","#6c6d9e")
_INTERVAL_COLORS = {"Genes":"#7966a8", "Regulatory intervals":"#ca8c36",
                    "Classifier feature intervals":"#2e8a70"}


def _safe(value):
    return escape(str(value if value is not None else "Not assessed"),quote=True)


def pack_intervals(rows):
    """Sort and pack without merging or dropping half-open occurrence pieces."""
    active, available = [], []
    n_lanes = 0
    packed=[]
    for row in sorted(rows,key=lambda r:(r["path_start0"],r["path_end0"],r["record_key"])):
        start,end = row["path_start0"],row["path_end0"]
        while active and active[0][0] <= start:
            _,lane=heapq.heappop(active)
            heapq.heappush(available,lane)
        if available:
            lane=heapq.heappop(available)
        else:
            lane=n_lanes
            n_lanes+=1
        heapq.heappush(active,(end,lane))
        packed.append((lane,row))
    return n_lanes,packed


def _empty_message(data,layer):
    states=[r["status"] for r in data["track_status"] if r["layer"]==layer]
    if states and all(x in ("Projected","Assessed") for x in states):
        return "No overlapping pieces in assessed records"
    if states and all(x=="Not_requested" for x in states):
        return "Not requested"
    return "No plotted pieces — see assessment status"


def _interval_trace(rows,color,label,partial,labels):
    pp=[r for _,r in rows]
    return go.Bar(x=[r["path_end0"]-r["path_start0"] for r in pp],
                  base=[r["path_start0"] for r in pp],y=[y for y,_ in rows],
                  orientation="h",width=.68,name=label,
                  marker=dict(color=color,pattern=dict(shape="/" if partial else "")),
                  text=[_safe(r["feature_name"]) for r in pp] if labels else None,
                  textposition="inside" if labels else "none",
                  customdata=[[_safe(r["feature_name"]),_safe(r["feature_id"]),_safe(r["chrom"]),
                               r["overlap_start0"],r["overlap_end0"],r["path_start0"],r["path_end0"],
                               r["fragment_order"],_safe(r["projected_strand"]),_safe(r["record_key"])]
                              for r in pp],
                  hovertemplate=("%{customdata[0]} · %{customdata[1]}<br>"
                                 "Reference %{customdata[2]}:[%{customdata[3]:,}, %{customdata[4]:,})<br>"
                                 "Path [%{customdata[5]:,}, %{customdata[6]:,})<br>"
                                 "Occurrence %{customdata[7]} · strand %{customdata[8]}<br>"
                                 "Record %{customdata[9]}<extra></extra>"))


def _marker_category(row,layer):
    if layer == "Graph junction checks":
        return ("Graph check present","#287f81","square") if row["status"]=="Present" else (
                "Graph check discrepancy","#be6149","diamond")
    if row["scan_status"]=="Completed":
        return {
            "Observed_partner":("Partner alignment observed","#267b67","circle"),
            "SA_only":("SA link only","#7468ad","diamond"),
            "No_candidate_detected":("No candidate detected","#c08737","circle-open"),
        }.get(row["evidence_status"],("Result unavailable","#929aa1","x"))
    return ("Not scanned / unavailable","#929aa1","x")


def make_multilayer_figure(data, visible_layers=LAYERS, *, labels=True):
    """Render every selected record on one coordinate axis or fail explicitly.

    The caller may hide whole tracks to fit the interactive budget; no intervals
    or junctions are silently sampled, merged, clipped, or resized.
    """
    if data["path_id"] is None:
        raise ValueError("No reported path to visualise.")
    layers=tuple(visible_layers)
    if len(set(layers)) != len(layers) or any(t not in LAYERS for t in layers):
        raise ValueError("Invalid visualisation layer selection.")
    by_track=defaultdict(list)
    for r in data["annotation_pieces"]+data["classifier_pieces"]:
        by_track[r["track"]].append(r)
    count=len(data["fragments"])+sum(len(by_track[t]) for t in layers)
    count+=sum(len(r["path_positions0"]) for r in data["junctions"])*sum(
        t in layers for t in ("Graph junction checks","BAM candidate scans"))
    if count > _MAX_MARKS:
        raise ValueError(f"{count:,} plotted records exceed the {_MAX_MARKS:,} mark limit. Hide one or more layers; no data have been truncated.")
    fig=go.Figure()
    chromosomes=sorted({r["chrom"] for r in data["fragments"]})
    for i,chrom in enumerate(chromosomes):
        rows=[r for r in data["fragments"] if r["chrom"]==chrom]
        fig.add_trace(go.Bar(x=[r["length_bp"] for r in rows],base=[r["path_start0"] for r in rows],
            y=[0]*len(rows),width=.76,orientation="h",marker=dict(color=_CHROM_COLORS[i%len(_CHROM_COLORS)],
            line=dict(color="#ffffff",width=.7)),name=_safe(chrom),
            text=[f'{r["order"]}: S{r["segment_id"]}{_safe(r["orientation"])}' for r in rows] if labels else None,
            textposition="inside" if labels else "none",
            customdata=[[r["order"],r["segment_id"],_safe(r["chrom"]),r["source_start"],r["source_end"],
                         _safe(r["orientation"]),r["path_start0"],r["path_end0"]] for r in rows],
            hovertemplate=("Occurrence %{customdata[0]} · S%{customdata[1]}%{customdata[5]}<br>"
                "Raw source %{customdata[2]}:%{customdata[3]:,}–%{customdata[4]:,} (inclusive)<br>"
                "Path [%{customdata[6]:,}, %{customdata[7]:,})<extra></extra>")))
    tickvals,ticktext=[0],["Fragments"]
    lane=1.5
    for layer in LAYERS:
        if layer not in layers:
            continue
        tickvals.append(lane)
        ticktext.append(layer)
        if layer in _INTERVAL_COLORS:
            n,packed=pack_intervals(by_track[layer])
            if lane+n > _MAX_LANES:
                raise ValueError("Overlapping intervals exceed the figure lane limit. Hide one or more layers; no data have been truncated.")
            if not packed:
                fig.add_annotation(xref="x domain",x=.5,y=lane,text=_empty_message(data,layer),
                                   showarrow=False,font=dict(size=11,color="#808890"))
            for partial in (False,True):
                group=[(lane+i,r) for i,r in packed if (not r["complete_in_one_fragment"])==partial]
                if group:
                    label=layer+(" · partial piece" if partial else " · whole in fragment")
                    fig.add_trace(_interval_trace(group,_INTERVAL_COLORS[layer],label,partial,labels))
            lane+=max(n,1)+.7
        else:
            grouped=defaultdict(list)
            for row in data["junctions"]:
                for pos in row["path_positions0"]:
                    grouped[_marker_category(row,layer)].append((pos,row))
            for (name,color,symbol),points in grouped.items():
                rows=[r for _,r in points]
                if layer=="Graph junction checks":
                    custom=[[_safe(r["check_type"]),r["occurrence_id"],_safe(r["vertex_a"]),_safe(r["vertex_b"]),
                             _safe(r["status"]),_safe(r["candidate_graph_lines"])] for r in rows]
                    hover=("Path boundary %{x:,}<br>Occurrence %{customdata[1]} · %{customdata[0]}<br>"
                           "%{customdata[2]} ↔ %{customdata[3]}<br>Graph status: %{customdata[4]}<br>"
                           "Reported graph lines: %{customdata[5]}<extra></extra>")
                else:
                    custom=[[_safe(r["check_type"]),r["occurrence_id"],_safe(r["read_display_status"]),
                             _safe(r["scan_id"]),_safe(r["n_candidate_read_keys"]),_safe(r["n_partner_geometry_observed"]),
                             _safe(r["coverage_status"]),_safe(r["n_SA_only"])] for r in rows]
                    hover=("Path boundary %{x:,}<br>Occurrence %{customdata[1]} · %{customdata[0]}<br>"
                           "Read assessment: %{customdata[2]}<br>Shared scan ID: %{customdata[3]}<br>"
                           "Candidate keys: %{customdata[4]}<br>Observed partner: %{customdata[5]}<br>"
                           "SA only: %{customdata[7]}<br>Coverage: %{customdata[6]}<extra></extra>")
                fig.add_trace(go.Scatter(x=[x for x,_ in points],y=[lane]*len(points),mode="markers",
                    name=name,marker=dict(color=color,size=10,symbol=symbol),customdata=custom,hovertemplate=hover,
                    cliponaxis=False))
            lane+=1.7
    # Draw exact fragment boundaries without scaling or stretching short fragments.
    # Limit cosmetic guide lines for very large paths; all fragments remain plotted.
    if len(data["fragments"])<=200:
        for r in data["fragments"][:-1]:
            fig.add_vline(x=r["path_end0"],line_dash="dot",line_color="#87929a",opacity=.35,layer="below")
    cyclic=data["topology"]=="Reported cyclic path"
    title=f'Path {data["path_id"]} — '+("linearized reported cyclic path (closure at both ends)" if cyclic else "reported linear path")
    height=min(2200,max(510,int(250+32*lane)))
    fig.update_layout(title=dict(text=title,x=.01),barmode="overlay",height=height,
        xaxis=dict(title="Position along reported path (bp; 0-based half-open)",range=[0,data["path_length_bp"]],
                   tickformat=",d",showgrid=True,gridcolor="rgba(140,150,160,.17)",fixedrange=False),
        yaxis=dict(tickmode="array",tickvals=tickvals,ticktext=ticktext,range=[lane-.4,-.9],
                   showgrid=False,zeroline=False,fixedrange=True,automargin=True),
        legend=dict(orientation="h",xref="container",x=.02,xanchor="left",yref="container",y=.01,yanchor="bottom"),
        margin=dict(l=25,r=30,t=65,b=150),uniformtext=dict(minsize=9,mode="hide"),
        hovermode="closest",dragmode="zoom",paper_bgcolor="#ffffff",plot_bgcolor="#ffffff",
        font=dict(color="#263746",size=12))
    return fig


def figure_config(data,fig):
    """Browser-side vector image export of the current interactive figure."""
    return dict(displaylogo=False,scrollZoom=True,
                toImageButtonOptions=dict(format="svg",filename=f'genomeloom_path_{data["path_id"]}_multilayer',
                                          width=1600,height=fig.layout.height,scale=1))
