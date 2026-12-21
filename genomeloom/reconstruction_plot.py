"""Exact-geometry generated candidate plots with independent display tracks."""
from collections import defaultdict
from html import escape
import math

import plotly.graph_objects as go

from genomeloom.topology_style import (
    chromosome_palette, occurrence_label, circular_layout, linear_layout,
    CIRCLE_LABEL_MIN_DEGREES, LINE_LABEL_MIN_FRACTION,
    CIRCLE_RING_BASE, CIRCLE_RING_THICKNESS, CIRCLE_RING_OUTLINE_WIDTH,
)
from genomeloom.visual_style import REVERSE_OUTLINE, PLOT_BACKGROUND

ORIENTATION_STYLE = {
    "+": ("Forward (+)", "#64748b", "solid"),
    "-": ("Reverse (−)", "#087e8b", "dash"),
}
JUNCTION_STYLE = {
    "reference": ("Reference junction", "#64748b", "circle", 5),
    "variant": ("Variant junction", "#c2410c", "diamond", 10),
}
GENE_COLORS = ("#7c3aed", "#be185d", "#047857", "#b45309", "#4338ca", "#334155")


def _spread(points, lo, hi, gap):
    """Preserve label order with a minimum gap in display coordinates."""
    if not points:
        return []
    if len(points) > 1:
        gap = min(gap, (hi - lo) / (len(points) - 1))
    out = []
    for p in points:
        out.append(max(lo, p, out[-1] + gap if out else lo))
    if out[-1] > hi:
        out[-1] = hi
        for i in range(len(out) - 2, -1, -1):
            out[i] = min(out[i], out[i + 1] - gap)
    return out


def _ring_labels(angles):
    if len(angles) <= 1:
        return list(angles)
    gaps = [(angles[(i + 1) % len(angles)] - a) % 360 for i,a in enumerate(angles)]
    i = max(range(len(gaps)), key=gaps.__getitem__)
    seam = (angles[i] + gaps[i] / 2) % 360
    order = sorted(range(len(angles)), key=lambda j: (angles[j] - seam) % 360)
    points = [(angles[j] - seam) % 360 for j in order]
    spaced = _spread(points, 5, 355, 10)
    result = [0] * len(angles)
    for j,p in zip(order, spaced):
        result[j] = (p + seam) % 360
    return result


def _arc(a, b, total):
    start, end = 360 * a / total, 360 * b / total
    steps = max(1, math.ceil((end-start) / 3))
    return [start + (end-start)*i/steps for i in range(steps+1)]


def _add_orientation(fig, rows, total, circular):
    for strand,(name,color,dash) in ORIENTATION_STYLE.items():
        subset = [r for r in rows if r["orientation"] == strand]
        if not subset:
            continue
        xs, ys, texts = [], [], []
        for r in subset:
            a,b = r["path_start0"],r["path_end0"]
            x = _arc(a,b,total) if circular else [a,b]
            label = f'Fragment {r["occurrence"]}{strand}<br>{name}'
            xs.extend(x + [None])
            ys.extend(([.865] if circular else [-.25])*len(x) + [None])
            texts.extend([label]*len(x) + [None])
        common = dict(name=name, mode="lines", line=dict(color=color, width=3, dash=dash),
                      text=texts, hovertemplate="%{text}<extra></extra>")
        if circular:
            fig.add_trace(go.Scatterpolar(theta=xs, r=ys, **common))
        else:
            fig.add_trace(go.Scatter(x=xs,y=ys,cliponaxis=False,**common))


def _add_junctions(fig, rows, total, circular):
    for kind,(name,color,symbol,size) in JUNCTION_STYLE.items():
        coords, texts = [], []
        for r in rows:
            if r["outgoing_junction"] is None or r["junction_kind"] != kind:
                continue
            end = r["path_end0"]
            text = (f'{escape(r["outgoing_junction"])} · {name}<br>'
                    f'After occurrence {r["occurrence"]} · traversal boundary {end:,} bp'
                    + ("<br>Closes this modeled cycle" if r["closes_cycle"] else ""))
            coords.append(360*end/total % 360 if circular else end)
            texts.append(text)
            if r["closes_cycle"] and not circular:
                coords.append(0)
                texts.append(text + "<br>Same closure shown at both ends")
        if not coords:
            continue
        common = dict(name=name, mode="markers",
                      marker=dict(color=color,symbol=symbol,size=size,
                                  line=dict(color=PLOT_BACKGROUND,width=.8)),
                      text=texts, hovertemplate="%{text}<extra></extra>")
        if circular:
            fig.add_trace(go.Scatterpolar(theta=coords,r=[1]*len(coords),**common))
        else:
            fig.add_trace(go.Scatter(x=coords,y=[0]*len(coords),cliponaxis=False,**common))


def _add_labels(fig, label_rows, total, circular):
    if not label_rows:
        return
    mids = [(a+b)/2 for a,b,_ in label_rows]
    labels = [r[2] for r in label_rows]
    if circular:
        angles = [360*p/total for p in mids]
        spaced = _ring_labels(angles)
        # Leader connects the true fragment midpoint to its offset label.
        theta,radius = [],[]
        for a,b in zip(angles,spaced):
            theta.extend([a,a,b,None])
            radius.extend([1.025,1.065,1.135,None])
        fig.add_trace(go.Scatterpolar(theta=theta,r=radius,mode="lines",showlegend=False,
                                      line=dict(color="#94a3b8",width=.8),hoverinfo="skip"))
        fig.add_trace(go.Scatterpolar(theta=spaced,r=[1.19]*len(labels),mode="text",text=labels,name="Fragment labels",
                                      showlegend=False,hoverinfo="skip",textfont=dict(size=11)))
    else:
        lanes = 2 if len(labels)>18 else 1
        for lane in range(lanes):
            idx = list(range(lane,len(labels),lanes))
            positions = [mids[i] for i in idx]
            spaced = _spread(positions,total*.018,total*.982,total*.045)
            y = .37 + lane*.21
            xs,ys = [],[]
            for a,b in zip(positions,spaced):
                xs.extend([a,a,b,None])
                ys.extend([.17,.23,y-.06,None])
            fig.add_trace(go.Scatter(x=xs,y=ys,mode="lines",showlegend=False,
                                     line=dict(color="#94a3b8",width=.8),hoverinfo="skip"))
            fig.add_trace(go.Scatter(x=spaced,y=[y]*len(idx),mode="text",
                                     text=[labels[i] for i in idx],name="Fragment labels",textfont=dict(size=11),
                                     cliponaxis=False,showlegend=False,hoverinfo="skip"))


def _add_genes(fig, pieces, total, circular):
    records = defaultdict(list)
    for p in pieces:
        a,b = p["path_start0"],p["path_end0"]
        if not 0 <= a < b <= total:
            raise ValueError("Invalid projected gene coordinates.")
        records[p["record_key"]].append(p)
    if len(records) > len(GENE_COLORS):
        raise ValueError("Display at most six gene annotation records.")
    for lane,(_,rows) in enumerate(sorted(records.items(), key=lambda item:
            (item[1][0]["feature_name"].casefold(), item[0]))):
        gene_name = rows[0]["feature_name"]
        short_name = gene_name if len(gene_name) <= 24 else gene_name[:21] + "…"
        legend_name = gene_name if len(gene_name) <= 16 else gene_name[:15] + "…"
        label = f"Gene {lane+1} · {escape(legend_name)}"
        texts = [
            f'{escape(p["feature_name"])} · {escape(p["feature_id"])}'
            f'<br>{escape(p["chrom"])}:[{p["overlap_start0"]:,}, {p["overlap_end0"]:,})'
            f'<br>Traversal [{p["path_start0"]:,}, {p["path_end0"]:,})'
            f'<br>Occurrence {p["fragment_order"]} · projected strand {p["projected_strand"]}'
            f'<br>{"Whole reference span in this fragment" if p["complete_in_one_fragment"] else "Partial reference span"}'
            for p in rows
        ]
        starts = [p["path_start0"] for p in rows]
        ends = [p["path_end0"] for p in rows]
        common = dict(name=label,marker=dict(color=GENE_COLORS[lane]),
                      text=texts,hovertemplate="%{text}<extra></extra>")
        longest = max(rows, key=lambda p:p["path_end0"]-p["path_start0"])
        midpoint = (longest["path_start0"] + longest["path_end0"])/2
        tag = dict(name="Gene label",mode="text",text=[escape(short_name)],showlegend=False,
                   hoverinfo="skip",textfont=dict(size=10,color=GENE_COLORS[lane]))
        if circular:
            fig.add_trace(go.Barpolar(r=[.045]*len(rows),base=[.76-.075*lane]*len(rows),
                         theta=[180*(a+b)/total for a,b in zip(starts,ends)],
                         width=[360*(b-a)/total for a,b in zip(starts,ends)],**common))
            fig.add_trace(go.Scatterpolar(theta=[360*midpoint/total],r=[.825-.075*lane],**tag))
        else:
            fig.add_trace(go.Bar(x=[b-a for a,b in zip(starts,ends)],base=starts,
                                 y=[-.57-.22*lane]*len(rows),orientation="h",width=.12,**common))
            fig.add_trace(go.Scatter(x=[midpoint],y=[-.46-.22*lane],cliponaxis=False,**tag))
    return len(records)


def _candidate_title(candidate, is_open, sample, assembly, invented_kind):
    title = ("GenomeLoom-generated open graph walk" if is_open
             else "GenomeLoom-generated graph candidate")
    if invented_kind:
        title = f"{escape(invented_kind)} · {title}"
    if sample is not None:
        context = escape(sample) + (" · " + escape(assembly) if assembly else "")
        title = f"{context}<br><sup>{title} · {escape(candidate['id'])}</sup>"
    return title


def _publication_layout(fig, *, circular, n_genes, identity_title):
    """Allocate the plot area independently of the reserved legend space.

    Fixed, padded legend entries wrap rather than crowding one long row.
    The number of rows is conservatively budgeted for two columns at
    desktop/laptop widths. Plotly's native responsive legend still wraps.
    """
    entries = sum(t.showlegend is not False for t in fig.data)
    rows = math.ceil(entries / 2)
    legend_height = 30 + 24 * rows
    top = 88 if identity_title else 50
    bottom = legend_height if circular else legend_height + 58
    area_height = 600 if circular else 185 + 32 * n_genes
    fig.update_layout(
        height=top + area_height + bottom,
        margin=dict(l=24 if circular else 34, r=24 if circular else 34,
                    t=top, b=bottom),
        font=dict(family="Arial, sans-serif", size=12),
        title=dict(x=.025,xanchor="left",y=.98,yanchor="top",font=dict(size=17)),
        legend_title_text="",
        legend=dict(orientation="h", x=.5, xanchor="center",
                    yref="container", y=.012, yanchor="bottom",
                    entrywidth=270, entrywidthmode="pixels",
                    font=dict(family="Arial, sans-serif",size=12)),
        hoverlabel=dict(namelength=-1),
    )


def make_generated_candidate_figure(candidate, *, circular=True, gene_pieces=(),
                                    show_all_labels=True, title_sample=None,
                                    title_assembly=None, invented_kind=None):
    """Render exact modeled traversal; source coordinates stay half-open."""
    total=candidate["traversal_length_bp"]
    rows=candidate["fragments"]
    if not rows or rows[-1]["path_end0"]!=total or total<=0:
        raise ValueError("Invalid generated candidate geometry.")
    is_open=rows[-1]["outgoing_junction"] is None
    if circular and is_open:
        raise ValueError("An open graph walk cannot be presented as a closed circular traversal.")
    palette=chromosome_palette(r["chromosome"] for r in rows)
    fig=go.Figure()
    labels=[]
    seen=set()
    cursor=0
    for row in rows:
        a,b=row["path_start0"],row["path_end0"]
        if a!=cursor or b-a!=row["length_bp"] or b<=a:
            raise ValueError("Noncontiguous generated traversal geometry.")
        cursor=b
        chrom=row["chromosome"]
        orientation=row["orientation"]
        label=occurrence_label(row["occurrence"],orientation)
        hover=(f'Occurrence {label} · {escape(row["segment_id"])}'
               f'<br>{escape(chrom)}:[{row["start0"]:,}, {row["end0"]:,})'
               f'<br>Traversal [{a:,}, {b:,}) bp'
               + ("<br>Exposed graph endpoint" if row["outgoing_junction"] is None else
                  f'<br>Outgoing junction {escape(row["outgoing_junction"])}'
                  f' ({row["junction_kind"]})')
               + (" · closes cycle" if row["closes_cycle"] else "")
               +"<extra></extra>")
        common=dict(name=escape(chrom),legendgroup=escape(chrom),
            showlegend=chrom not in seen,marker=dict(color=palette[chrom],
                line=dict(color=REVERSE_OUTLINE if orientation=="-" else PLOT_BACKGROUND,
                          width=CIRCLE_RING_OUTLINE_WIDTH if circular else 1.2)),
            hovertemplate=hover)
        seen.add(chrom)
        if circular:
            width=360*(b-a)/total
            theta=360*(a+b)/(2*total)
            fig.add_trace(go.Barpolar(r=[CIRCLE_RING_THICKNESS],base=[CIRCLE_RING_BASE],
                                     theta=[theta],width=[width],**common))
            if show_all_labels or width>=CIRCLE_LABEL_MIN_DEGREES:
                labels.append((a,b,label))
        else:
            fig.add_trace(go.Bar(x=[b-a],base=[a],y=[0],orientation="h",width=.28,**common))
            if show_all_labels or (b-a)/total>=LINE_LABEL_MIN_FRACTION:
                labels.append((a,b,label))
    _add_orientation(fig,rows,total,circular)
    _add_junctions(fig,rows,total,circular)
    _add_labels(fig,labels,total,circular)
    n_genes=_add_genes(fig,gene_pieces,total,circular)
    title=_candidate_title(candidate,is_open,title_sample,title_assembly,invented_kind)
    if circular:
        fig.update_layout(**circular_layout(total,"graph candidate"))
        fig.update_layout(polar_radialaxis_range=[0,1.27])
    else:
        fig.update_layout(**linear_layout(total))
        fig.update_layout(yaxis=dict(showticklabels=False,showgrid=False,zeroline=False,
                                     range=[-.72-.22*max(0,n_genes-1),.72],fixedrange=True))
        fig.update_xaxes(title="Position along generated candidate traversal (bp)",tickformat=",d")
    _publication_layout(fig,circular=circular,n_genes=n_genes,
                        identity_title=title_sample is not None)
    fig.update_layout(title_text=title)
    return fig
