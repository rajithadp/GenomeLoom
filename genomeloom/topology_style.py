"""Presentation-only settings shared by the reported-path topology diagrams."""
from __future__ import annotations

from genomeloom.visual_style import COLORS, chromosome_palette, plot_style, PLOT_BACKGROUND
# Radius is normalized to one, independent of total traversal length. Only the
# radial appearance changes; segment midpoints and angular widths stay exact.
CIRCLE_RING_THICKNESS = .06
CIRCLE_RING_BASE = 1.0 - CIRCLE_RING_THICKNESS
CIRCLE_RING_OUTLINE_WIDTH = .9
CIRCLE_LABEL_MIN_DEGREES = 25
LINE_LABEL_MIN_FRACTION = .10


def occurrence_label(occurrence, strand):
    """Compact display label; full native fragment ID stays in hover and tables."""
    return f"{occurrence}{strand}"


def circular_layout(total_bp, wording):
    """Keep enough space around the narrow ring for short, exterior labels."""
    return dict(
        **plot_style(),
        height=500,
        margin=dict(l=20, r=20, t=20, b=65),
        legend_title_text="Source chromosome",
        legend=dict(orientation="h", y=-.06, yanchor="top"),
        polar=dict(radialaxis=dict(visible=False, range=[0, 1.22]),
                   angularaxis=dict(visible=False, direction="clockwise", rotation=90), bgcolor=PLOT_BACKGROUND),
        annotations=[dict(text=f"{total_bp:,} bp<br>{wording}", x=.5, y=.5,
                          xref="paper", yref="paper", showarrow=False,
                          font=dict(size=14))],
    )


def linear_layout(total_bp):
    return dict(
        **plot_style(),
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
