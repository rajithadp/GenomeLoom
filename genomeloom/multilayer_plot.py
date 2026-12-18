"""One exact path-coordinate axis for report-derived genomic and junction layers."""
from __future__ import annotations

from collections import defaultdict
from html import escape
import heapq

import plotly.graph_objects as go

from genomeloom.multilayer_data import LAYERS
from genomeloom.multilayer_inspection import CN_LAYER
from genomeloom.topology_style import chromosome_palette, occurrence_label, LINE_LABEL_MIN_FRACTION

from genomeloom.visual_style import (TRACK_COLORS as _INTERVAL_COLORS, EVIDENCE_COLORS, CN_SEGMENT,
    REVERSE_OUTLINE, PLOT_BACKGROUND, MUTED, CN_BASELINE, plot_style)

_MAX_MARKS = 20000
_MAX_LANES = 65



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
        return ("Graph check present",EVIDENCE_COLORS["present"],"square") if row["status"]=="Present" else (
                "Graph check discrepancy",EVIDENCE_COLORS["discrepancy"],"diamond")
    if row["scan_status"]=="Completed":
        return {
            "Observed_partner":("Partner alignment observed",EVIDENCE_COLORS["observed_partner"],"circle"),
            "SA_only":("SA link only",EVIDENCE_COLORS["sa_only"],"diamond"),
            "No_candidate_detected":("No candidate detected",EVIDENCE_COLORS["no_candidate"],"circle-open"),
        }.get(row["evidence_status"],("Result unavailable",EVIDENCE_COLORS["unavailable"],"x"))
    return ("Not scanned / unavailable",EVIDENCE_COLORS["unavailable"],"x")



def cn_hover_data(row):
    """Hover carries exact native graph line and both distinct demand values."""
    return [row["fragment_order"],row["tile_order"],row["graph_line"],_safe(row["chrom"]),
            row["source_start"],row["source_end"],row["path_start0"],row["path_end0"],
            _safe(row["orientation"]),row["graph_CN"],row["all_path_demand"],
            row["selected_path_group_demand"],row["selected_path_group_traversals"],
            _safe(row["allocation_review_status"]),_safe(row["has_negative_reported_CN"])]


CN_HOVER=("Occurrence %{customdata[0]} · tile %{customdata[1]} · graph line %{customdata[2]}<br>"
          "Raw source %{customdata[3]}:%{customdata[4]:,}–%{customdata[5]:,} (inclusive)<br>"
          "Path [%{customdata[6]:,}, %{customdata[7]:,}) · %{customdata[8]}<br>"
          "Reported graph CN: %{customdata[9]}<br>All-path demand: %{customdata[10]}<br>"
          "Selected path contribution to graph group: %{customdata[11]}<br>"
          "Selected traversals of graph group: %{customdata[12]}<br>"
          "Allocation review: %{customdata[13]} · negative CN: %{customdata[14]}<extra></extra>")


def _cn_trace(rows):
    x,y,custom=[],[],[]
    for r in rows:
        a,b=r["path_start0"],r["path_end0"]
        # Explicit horizontal segments, never interpolate across edges/gaps.
        x.extend((a,(a+b)/2,b,None))
        y.extend((r["graph_CN"],r["graph_CN"],r["graph_CN"],None))
        custom.extend((cn_hover_data(r),cn_hover_data(r),cn_hover_data(r),[None]*15))
    return go.Scatter(x=x,y=y,yaxis="y2",mode="lines",connectgaps=False,
                      name="Reported graph sequence CN",line=dict(color=CN_SEGMENT,width=3),
                      customdata=custom,hovertemplate=CN_HOVER)


def _selected_fragment(data,order):
    if order is None:
        return None
    hits=[f for f in data["fragments"] if f["order"]==order]
    if len(hits)!=1:
        raise ValueError("Select an existing fragment occurrence.")
    return hits[0]


def make_multilayer_figure(data, visible_layers=LAYERS, *, labels=True, selected_fragment=None, focus=False):
    """Render every selected record on one coordinate axis or fail explicitly.

    The caller may hide whole tracks to fit the interactive budget; no intervals
    or junctions are silently sampled, merged, clipped, or resized.
    """
    if data["path_id"] is None:
        raise ValueError("No reported path to visualise.")
    layers=tuple(visible_layers)
    if len(set(layers)) != len(layers) or any(t not in LAYERS for t in layers):
        raise ValueError("Invalid visualisation layer selection.")
    chosen=_selected_fragment(data,selected_fragment)
    if focus and chosen is None:
        raise ValueError("Select a fragment before focusing the coordinate axis.")
    cn_rows=data.get("sequence_copy_number",[]) if CN_LAYER in layers else []
    by_track=defaultdict(list)
    for r in data["annotation_pieces"]+data["classifier_pieces"]:
        by_track[r["track"]].append(r)
    count=len(data["fragments"])+3*len(cn_rows)+sum(len(by_track[t]) for t in layers)
    count+=sum(len(r["path_positions0"]) for r in data["junctions"])*sum(
        t in layers for t in ("Graph junction checks","BAM candidate scans"))
    if count > _MAX_MARKS:
        raise ValueError(f"{count:,} plotted records exceed the {_MAX_MARKS:,} mark limit. Hide one or more layers; no data have been truncated.")
    fig=go.Figure()
    palette=chromosome_palette(r["chrom"] for r in data["fragments"])
    for chrom in palette:
        rows=[r for r in data["fragments"] if r["chrom"]==chrom]
        fig.add_trace(go.Bar(x=[r["length_bp"] for r in rows],base=[r["path_start0"] for r in rows],
            y=[0]*len(rows),width=.76,orientation="h",marker=dict(color=palette[chrom],
            line=dict(color=[REVERSE_OUTLINE if r["orientation"]=="-" else PLOT_BACKGROUND for r in rows],width=.9)),name=_safe(chrom),
            text=[occurrence_label(r["order"],r["orientation"]) if r["length_bp"]/data["path_length_bp"]>=LINE_LABEL_MIN_FRACTION
                  else "" for r in rows] if labels else None,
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
        if layer==CN_LAYER:
            if cn_rows:
                fig.add_trace(_cn_trace(cn_rows))
            else:
                tickvals.append(lane)
                ticktext.append("Graph sequence CN")
                fig.add_annotation(xref="x domain",x=.5,y=lane,
                    text="Not assessed — see all-path flow status",showarrow=False,
                    font=dict(size=11,color=MUTED))
                lane+=1.7
            continue
        tickvals.append(lane)
        ticktext.append(layer)
        if layer in _INTERVAL_COLORS:
            n,packed=pack_intervals(by_track[layer])
            if lane+n > _MAX_LANES:
                raise ValueError("Overlapping intervals exceed the figure lane limit. Hide one or more layers; no data have been truncated.")
            if not packed:
                fig.add_annotation(xref="x domain",x=.5,y=lane,text=_empty_message(data,layer),
                                   showarrow=False,font=dict(size=11,color=MUTED))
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
            fig.add_vline(x=r["path_end0"],line_dash="dot",line_color=CN_BASELINE,opacity=.35,layer="below")
    cyclic=data["topology"]=="Reported cyclic path"
    title=f'Path {data["path_id"]} — '+("linearized reported cyclic path (closure at both ends)" if cyclic else "reported linear path")
    height=min(2200,max(510,int(250+32*lane))+(150 if cn_rows else 0))
    fig.update_layout(title=dict(text=title,x=.01),barmode="overlay",height=height,
        xaxis=dict(title="Position along reported path (bp; 0-based half-open)",range=[chosen["path_start0"],chosen["path_end0"]] if focus else [0,data["path_length_bp"]],
                   tickformat=",d",showgrid=True,gridcolor="rgba(140,150,160,.17)",fixedrange=False),
        yaxis=dict(tickmode="array",tickvals=tickvals,ticktext=ticktext,range=[lane-.4,-.9],
                   showgrid=False,zeroline=False,fixedrange=True,automargin=True),
        legend=dict(orientation="h",xref="container",x=.02,xanchor="left",yref="container",y=.01,yanchor="bottom"),
        margin=dict(l=25,r=30,t=65,b=150),uniformtext=dict(minsize=9,mode="hide"),
        hovermode="closest",dragmode="zoom",**plot_style())
    if cn_rows:
        fig.update_layout(yaxis=dict(domain=[0,.73]),
            yaxis2=dict(domain=[.80,1],anchor="x",title="Graph CN",
                        showgrid=True,gridcolor="rgba(140,150,160,.17)",
                        fixedrange=True,zeroline=True,rangemode="tozero"))
    if chosen:
        a,b=chosen["path_start0"],chosen["path_end0"]
        fig.add_shape(type="rect",xref="x",yref="y domain",x0=a,x1=b,y0=0,y1=1,
                      fillcolor="rgba(31,119,180,.12)",line=dict(color=CN_SEGMENT,width=1.5),
                      layer="below")
        if cn_rows:
            fig.add_shape(type="rect",xref="x",yref="y2 domain",x0=a,x1=b,y0=0,y1=1,
                          fillcolor="rgba(31,119,180,.12)",line=dict(color=CN_SEGMENT,width=1.5),
                          layer="below")
    return fig


def figure_config(data,fig,layout="linear"):
    """Browser-side vector image export of the current interactive figure."""
    return dict(displaylogo=False,scrollZoom=True,
                toImageButtonOptions=dict(format="svg",filename=f'genomeloom_path_{data["path_id"]}_{layout}_multilayer',
                                          width=1600,height=fig.layout.height,scale=1))
