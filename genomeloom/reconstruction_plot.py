"""Plot generated graph candidates without synthesizing external caller records."""
from html import escape

import plotly.graph_objects as go

from genomeloom.topology_style import (
    chromosome_palette, occurrence_label, circular_layout, linear_layout,
    CIRCLE_LABEL_MIN_DEGREES, LINE_LABEL_MIN_FRACTION,
    CIRCLE_RING_BASE, CIRCLE_RING_THICKNESS, CIRCLE_RING_OUTLINE_WIDTH,
)
from genomeloom.visual_style import REVERSE_OUTLINE, PLOT_BACKGROUND


def make_generated_candidate_figure(candidate, *, circular=True):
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
    labels,angles=[],[]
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
                line=dict(color=REVERSE_OUTLINE if orientation=="-" else PLOT_BACKGROUND,width=CIRCLE_RING_OUTLINE_WIDTH if circular else 1.5)),
            hovertemplate=hover)
        seen.add(chrom)
        if circular:
            width=360*(b-a)/total
            theta=360*(a+b)/(2*total)
            fig.add_trace(go.Barpolar(r=[CIRCLE_RING_THICKNESS],base=[CIRCLE_RING_BASE],theta=[theta],width=[width],**common))
            if width>=CIRCLE_LABEL_MIN_DEGREES:
                labels.append(label)
                angles.append(theta)
        else:
            fig.add_trace(go.Bar(x=[b-a],base=[a],y=["Candidate traversal"],orientation="h",
                text=[label if (b-a)/total>=LINE_LABEL_MIN_FRACTION else ""],
                textposition="inside",**common))
    if circular:
        if labels:
            fig.add_trace(go.Scatterpolar(r=[1.09]*len(labels),theta=angles,
                text=labels,mode="text",showlegend=False,hoverinfo="skip",textfont=dict(size=12)))
        fig.update_layout(**circular_layout(total,"graph candidate"))
    else:
        fig.update_layout(**linear_layout(total))
        fig.update_xaxes(title="Position along generated candidate traversal (bp)")
    fig.update_layout(title="GenomeLoom-generated open graph walk" if is_open else "GenomeLoom-generated graph candidate")
    return fig
