"""Circular replay of the exact occurrence coordinates used by the linear view."""
from collections import defaultdict

import plotly.graph_objects as go

from genomeloom.multilayer_data import LAYERS
from genomeloom.multilayer_inspection import CN_LAYER
from genomeloom.multilayer_plot import (
    _INTERVAL_COLORS, _MAX_MARKS, _marker_category, _safe, _selected_fragment,
    cn_hover_data, CN_HOVER, pack_intervals,
)
from genomeloom.visual_style import (GRID, SELECTED_OUTLINE, REVERSE_OUTLINE,
    PLOT_BACKGROUND, cn_colorscale, plot_style)
from genomeloom.topology_style import (
    chromosome_palette, occurrence_label, CIRCLE_LABEL_MIN_DEGREES,
    CIRCLE_RING_THICKNESS, CIRCLE_RING_OUTLINE_WIDTH,
)


def make_circular_multilayer_figure(data, visible_layers=LAYERS, *, labels=True, selected_fragment=None):
    """Render one turn of a reported cyclic path; each closure is marked once."""
    if data["topology"] != "Reported cyclic path" or not data["path_length_bp"]:
        raise ValueError("Circular tracks require a reported cyclic path.")
    layers=tuple(visible_layers)
    if len(set(layers)) != len(layers) or any(t not in LAYERS for t in layers):
        raise ValueError("Invalid visualisation layer selection.")
    chosen=_selected_fragment(data,selected_fragment)
    total=data["path_length_bp"]
    def angle(x):
        return 360*x/total
    cn=data["sequence_copy_number"] if CN_LAYER in layers else []
    by_track=defaultdict(list)
    for r in data["annotation_pieces"]+data["classifier_pieces"]:
        by_track[r["track"]].append(r)
    count=len(data["fragments"])+len(cn)+sum(len(by_track[t]) for t in layers)
    count+=len(data["junctions"])*sum(t in layers for t in ("Graph junction checks","BAM candidate scans"))
    if count>_MAX_MARKS:
        raise ValueError("Circular track mark limit exceeded. Hide layers; no data have been truncated.")
    packed={}
    units=1.6
    for layer in LAYERS:
        if layer not in layers:
            continue
        n,p=pack_intervals(by_track[layer]) if layer in _INTERVAL_COLORS else (1,[])
        packed[layer]=(max(n,1),p)
        units+=max(n,1)+.3
    if units>20:
        raise ValueError("Too many overlapping circular tracks. Hide layers or use Linear tracks; no data have been truncated.")
    # Reserve a fixed narrow chromosome ring. With only a few selected layers,
    # cap lane spacing so the tracks do not expand into a solid doughnut.
    step=min(.08,.72/units)
    fig=go.Figure()
    def bars(rows,base,thickness,**kw):
        fig.add_trace(go.Barpolar(
            theta=[angle((r["path_start0"]+r["path_end0"])/2) for r in rows],
            width=[angle(r["path_end0"]-r["path_start0"]) for r in rows],
            r=[thickness]*len(rows),base=[base]*len(rows),**kw))
    def guide(radius):
        fig.add_trace(go.Scatterpolar(theta=list(range(0,361,5)),r=[radius]*73,
            mode="lines",line=dict(color=GRID,width=1),hoverinfo="skip",showlegend=False))
    outer=1.08
    fragment_base=outer-CIRCLE_RING_THICKNESS
    palette=chromosome_palette(r["chrom"] for r in data["fragments"])
    for chrom,color in palette.items():
        rows=[r for r in data["fragments"] if r["chrom"]==chrom]
        bars(rows,fragment_base,CIRCLE_RING_THICKNESS,name=_safe(chrom),marker=dict(color=color,
            line=dict(color=[SELECTED_OUTLINE if chosen and r["order"]==chosen["order"] else
                             REVERSE_OUTLINE if r["orientation"]=="-" else PLOT_BACKGROUND for r in rows],
                      width=[3 if chosen and r["order"]==chosen["order"] else CIRCLE_RING_OUTLINE_WIDTH for r in rows])),
            customdata=[[r["order"],_safe(r["segment_id"]),_safe(r["chrom"]),r["source_start"],
                         r["source_end"],r["orientation"],r["path_start0"],r["path_end0"]] for r in rows],
            hovertemplate=("Occurrence %{customdata[0]} · S%{customdata[1]}%{customdata[5]}<br>"
                "Raw source %{customdata[2]}:%{customdata[3]:,}–%{customdata[4]:,} (inclusive)<br>"
                "Path [%{customdata[6]:,}, %{customdata[7]:,})<extra></extra>"))
    if labels:
        rows=[r for r in data["fragments"] if angle(r["length_bp"])>=CIRCLE_LABEL_MIN_DEGREES]
        if rows:
            fig.add_trace(go.Scatterpolar(theta=[angle((r["path_start0"]+r["path_end0"])/2) for r in rows],
                r=[outer+.07]*len(rows),mode="text",text=[occurrence_label(r["order"],r["orientation"]) for r in rows],
                textfont=dict(size=11),hoverinfo="skip",showlegend=False))
    edge=fragment_base-.035
    for layer,(n,rows) in packed.items():
        radii=[edge-(i+.5)*step for i in range(n)]
        for radius in radii:
            guide(radius)
        if layer==CN_LAYER and cn:
            vals=[r["graph_CN"] for r in cn]
            lo,hi=min(vals),max(vals)
            marker=dict(color=vals,colorscale=cn_colorscale(),cmin=lo if lo!=hi else lo-.5,
                cmax=hi if lo!=hi else hi+.5,showscale=True,
                colorbar=dict(title="Graph CN",len=.55,thickness=13,x=1.01,
                              **({"tickvals":[lo]} if lo==hi else {})))
            bars(cn,radii[0]-.37*step,.74*step,name="Reported graph sequence CN",
                marker=marker,customdata=[cn_hover_data(r) for r in cn],hovertemplate=CN_HOVER)
        elif layer in _INTERVAL_COLORS:
            for lane in range(n):
                for partial in (False,True):
                    rr=[r for i,r in rows if i==lane and (not r["complete_in_one_fragment"])==partial]
                    if not rr:
                        continue
                    name=layer+(" · partial piece" if partial else " · whole in fragment")
                    already=any(t.name==name for t in fig.data)
                    bars(rr,radii[lane]-.34*step,.68*step,name=name,legendgroup=name,showlegend=not already,
                        marker=dict(color=_INTERVAL_COLORS[layer],pattern=dict(shape="/" if partial else "")),
                        customdata=[[_safe(r["feature_name"]),_safe(r["feature_id"]),_safe(r["chrom"]),
                            r["overlap_start0"],r["overlap_end0"],r["path_start0"],r["path_end0"],
                            r["fragment_order"],_safe(r["projected_strand"]),_safe(r["record_key"])] for r in rr],
                        hovertemplate=("%{customdata[0]} · %{customdata[1]}<br>"
                            "Reference %{customdata[2]}:[%{customdata[3]:,}, %{customdata[4]:,})<br>"
                            "Path [%{customdata[5]:,}, %{customdata[6]:,})<br>"
                            "Occurrence %{customdata[7]} · strand %{customdata[8]}<br>"
                            "Record %{customdata[9]}<extra></extra>"))
        elif layer in ("Graph junction checks","BAM candidate scans"):
            grouped=defaultdict(list)
            for r in data["junctions"]:
                grouped[_marker_category(r,layer)].append(r)
            for (name,color,symbol),rr in grouped.items():
                custom=[[_safe(r["check_type"]),r["occurrence_id"],_safe(r["path_positions0"]),
                         _safe(r["vertex_a"]),_safe(r["vertex_b"]),_safe(r["status"]),
                         _safe(r["read_display_status"]),_safe(r["scan_id"]),_safe(r["n_candidate_read_keys"]),
                         _safe(r["n_partner_geometry_observed"]),_safe(r["n_SA_only"]),_safe(r["coverage_status"])] for r in rr]
                hover=("Occurrence %{customdata[1]} · %{customdata[0]}<br>"
                       "Path boundary/boundaries %{customdata[2]}<br>"
                       "%{customdata[3]} ↔ %{customdata[4]}<br>Graph status: %{customdata[5]}")
                if layer=="BAM candidate scans":
                    hover+=("<br>Read assessment: %{customdata[6]}<br>Shared scan ID: %{customdata[7]}"
                            "<br>Candidate keys: %{customdata[8]}<br>Observed partner: %{customdata[9]}"
                            "<br>SA only: %{customdata[10]}<br>Coverage: %{customdata[11]}")
                fig.add_trace(go.Scatterpolar(theta=[angle(r["path_positions0"][0]) for r in rr],
                    r=[radii[0]]*len(rr),mode="markers",name=name,marker=dict(color=color,size=8,symbol=symbol),
                    customdata=custom,hovertemplate=hover+"<extra></extra>"))
        edge-=(n+.3)*step
    fig.update_layout(title=dict(text=f'Path {data["path_id"]} — reported cyclic path',x=.01),
        height=730,polar=dict(barmode="overlay",radialaxis=dict(visible=False,range=[0,1.22]),
            angularaxis=dict(visible=False,direction="clockwise",rotation=90),bgcolor=PLOT_BACKGROUND),
        annotations=[dict(text=f"{total:,} bp<br>reported cycle",x=.5,y=.5,xref="paper",yref="paper",
            showarrow=False,font=dict(size=14))],
        legend=dict(orientation="h",xref="container",x=.02,xanchor="left",yref="container",y=.01,yanchor="bottom"),
        margin=dict(l=25,r=105,t=65,b=130),**plot_style())
    return fig
