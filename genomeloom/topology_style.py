"""Presentation-only settings shared by the reported-path topology diagrams."""
from __future__ import annotations

COLORS = ("#2B7A78", "#B95D7B", "#497EB0", "#8A6CB0", "#BF8540", "#529A72",
          "#718096", "#CA6553", "#5D6A9E", "#997B51")
CIRCLE_LABEL_MIN_DEGREES = 25
LINE_LABEL_MIN_FRACTION = .10


def chromosome_palette(chromosomes):
    """Stable colors per displayed chromosome inventory."""
    return {c: COLORS[i % len(COLORS)] for i,c in enumerate(sorted(set(chromosomes)))}


def occurrence_label(occurrence, strand):
    """Compact display label; full native fragment ID stays in hover and tables."""
    return f"{occurrence}{strand}"


def circular_layout(total_bp, wording):
    """Keep enough space around a larger ring for short, exterior labels."""
    return dict(
        height=500,
        margin=dict(l=20, r=20, t=20, b=65),
        legend_title_text="Source chromosome",
        legend=dict(orientation="h", y=-.06, yanchor="top"),
        polar=dict(radialaxis=dict(visible=False, range=[0, 1.22]),
                   angularaxis=dict(visible=False, direction="clockwise", rotation=90)),
        annotations=[dict(text=f"{total_bp:,} bp<br>{wording}", x=.5, y=.5,
                          xref="paper", yref="paper", showarrow=False,
                          font=dict(size=14))],
    )


def linear_layout(total_bp):
    return dict(
        height=260,
        margin=dict(l=20, r=20, t=60, b=55),
        legend_title_text="Source chromosome",
        legend=dict(orientation="h", y=1.02, yanchor="bottom"),
        barmode="overlay",
        xaxis=dict(title="Position along reported path (bp)", range=[0,total_bp]),
        yaxis=dict(showticklabels=False),
    )


def topology_plot_config():
    """Plotly's built-in browser vector download; no server or Kaleido needed."""
    return dict(displaylogo=False, scrollZoom=True,
                toImageButtonOptions=dict(format="svg", filename="genomeloom_reported_path"))
