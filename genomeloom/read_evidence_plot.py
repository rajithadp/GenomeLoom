"""Visualise one selected candidate pair without reopening or realigning BAM reads.

The plot describes query *spans*, not base-level alignment or the complete set
of alignments for a read. Only the two geometries retained by scan_bam are used.
"""
from __future__ import annotations

from dataclasses import dataclass, fields
from html import escape
from typing import Any

import plotly.graph_objects as go

from genomeloom.junction_evidence import Alignment, Endpoint

from genomeloom.visual_style import SV_COLORS, PLOT_BACKGROUND, plot_style

COLORS = {"+": SV_COLORS["DUP"], "-": SV_COLORS["BND"]}
SOURCE_LABELS = {
    "record_CIGAR": "Detailed BAM record",
    "SA_reported_span": "Approximate SA-reported span",
}


@dataclass(frozen=True)
class ReadPairGeometry:
    early: Alignment
    late: Alignment
    early_junction: Endpoint
    late_junction: Endpoint
    early_anchor: str
    late_anchor: str
    early_delta: int
    late_delta: int
    gap_bp: int
    ambiguous: bool

    @property
    def read_length(self) -> int:
        return self.early.qlength

    @property
    def join_bounds(self) -> tuple[int, int]:
        return tuple(sorted((self.early.qend, self.late.qstart)))

    @property
    def join_label(self) -> str:
        if self.gap_bp > 0:
            return f"Query gap: {self.gap_bp:,} bp"
        if self.gap_bp < 0:
            return f"Query overlap: {-self.gap_bp:,} bp"
        return "Contiguous reported spans (0 bp gap)"


def read_pair_geometry(row: dict[str, Any], endpoint_a: dict, endpoint_b: dict) -> ReadPairGeometry:
    """Reconstruct and check scanner-exported geometry; no CIGAR re-interpretation."""
    def span(prefix):
        a = Alignment(**{f.name: row[f"{prefix}_{f.name}"] for f in fields(Alignment)})
        if (a.strand not in COLORS or a.coordinate_basis not in SOURCE_LABELS
                or not (0 <= a.qstart < a.qend <= a.qlength)
                or not (0 <= a.start0 < a.end0)):
            raise ValueError(f"Invalid {prefix} alignment span.")
        return a

    early, late = span("early"), span("late")
    if (early.qlength != late.qlength or early.qstart >= late.qstart
            or early.qend >= late.qend):
        raise ValueError("Selected alignments do not describe an ordered pair on the same query.")
    gap = late.qstart - early.qend
    if gap != row["query_gap_bp"]:
        raise ValueError("Reported query gap/overlap differs from the stored spans.")
    actual = sum(a.coordinate_basis == "record_CIGAR" for a in (early, late))
    expected = {
        ("SA_link_and_partner_geometry_observed", "both_record_CIGARs"): 2,
        ("SA_link_only", "record_CIGAR_and_SA_reported_span"): 1,
    }
    if expected.get((row["evidence"], row["endpoint_geometry_basis"])) != actual:
        raise ValueError("Alignment basis differs from the reported evidence class.")
    direction = row["query_direction"]
    if direction not in ("A_to_B", "B_to_A"):
        raise ValueError("Unknown reported query direction.")
    first, second = ("A", "B") if direction == "A_to_B" else ("B", "A")
    anchors = {"A": Endpoint(**endpoint_a), "B": Endpoint(**endpoint_b)}
    exit_end, entry_end = early.query_end("right"), late.query_end("left")
    for end, label in ((exit_end, first), (entry_end, second)):
        anchor = anchors[label]
        if (end.chrom != anchor.chrom or end.side != anchor.side
                or end.pos1 - anchor.pos1 != row[f"endpoint_{label}_delta_bp"]):
            raise ValueError("Selected geometry differs from the stored oriented endpoint assignment.")
    return ReadPairGeometry(early, late, exit_end, entry_end, first, second,
                            row[f"endpoint_{first}_delta_bp"], row[f"endpoint_{second}_delta_bp"],
                            gap, row["endpoint_assignment_ambiguous"])


def alignment_detail_rows(pair: ReadPairGeometry) -> list[dict]:
    """Two rows with explicit coordinate conventions and junction-side metadata."""
    rows = []
    for label, a, end, anchor, delta in (
        ("Earlier", pair.early, pair.early_junction, pair.early_anchor, pair.early_delta),
        ("Later", pair.late, pair.late_junction, pair.late_anchor, pair.late_delta),
    ):
        rows.append(dict(alignment=label, coordinate_basis=a.coordinate_basis,
                         chromosome=a.chrom, reference_start1=a.start0 + 1,
                         reference_end1=a.end0, reference_strand=a.strand,
                         query_start0=a.qstart, query_end0=a.qend, query_length=a.qlength,
                         query_span_bp=a.qend - a.qstart, aligned_bases_reported=a.aligned_bases,
                         mapq=a.mapq, junction_anchor=anchor, junction_position1=end.pos1,
                         junction_reference_end=end.side, signed_endpoint_delta_bp=delta,
                         terminal_indel_in_CIGAR=a.terminal_indel))
    return rows


def make_read_pair_figure(pair: ReadPairGeometry, flank_bp: int | None = None) -> go.Figure:
    """Plot separate lanes so query overlaps are visible without occlusion."""
    fig = go.Figure()
    for label, a, end, anchor, delta in (
        ("Earlier", pair.early, pair.early_junction, pair.early_anchor, pair.early_delta),
        ("Later", pair.late, pair.late_junction, pair.late_anchor, pair.late_delta),
    ):
        source = SOURCE_LABELS[a.coordinate_basis]
        refdir = "increasing →" if a.strand == "+" else "← decreasing"
        hover = (
            f"<b>{label} alignment</b><br>{source}<br>"
            f"Query [{a.qstart:,}, {a.qend:,}) of {a.qlength:,} bp<br>"
            f"Reference {escape(a.chrom)}:{a.start0+1:,}–{a.end0:,} ({a.strand})<br>"
            f"Reference coordinates {refdir} in original query order<br>"
            f"MAPQ {a.mapq} · aligned bases {a.aligned_bases:,}<br>"
            f"Junction {anchor}: {escape(end.chrom)}:{end.pos1:,} {end.side}<br>"
            f"Signed anchor delta: {delta:+,} bp<extra></extra>"
        )
        lane = f"{label} · {a.strand}"
        fig.add_trace(go.Bar(
            x=[a.qend-a.qstart], base=[a.qstart], y=[lane], width=0.46,
            orientation="h", name=source, showlegend=False,
            marker=dict(color=COLORS[a.strand],
                        line=dict(color=COLORS[a.strand], width=1.5),
                        pattern=dict(shape="/" if a.coordinate_basis == "SA_reported_span" else "",
                                     solidity=0.22, fgcolor=PLOT_BACKGROUND)),
            hovertemplate=hover,
        ))
    lo, hi = pair.join_bounds
    if lo == hi:
        fig.add_vline(x=lo, line_dash="dot", line_color=SV_COLORS["INV"], line_width=2)
    else:
        fig.add_vrect(x0=lo, x1=hi, fillcolor=SV_COLORS["INV"], opacity=0.28,
                      line_color=SV_COLORS["INV"], line_width=1, layer="below")
    if flank_bp is None:
        xrange = [0, pair.read_length]
    else:
        if not isinstance(flank_bp, int) or flank_bp < 1:
            raise ValueError("Junction flank must be a positive integer.")
        xrange = [max(0, lo-flank_bp), min(pair.read_length, hi+flank_bp)]
    fig.update_layout(
        **plot_style(),
        height=285, margin=dict(l=110, r=20, t=48, b=58), barmode="overlay",
        title=dict(text=pair.join_label, x=0.02, xanchor="left", font=dict(size=15)),
        xaxis=dict(title="Original read position (bp; 0-based half-open)",
                   range=xrange, tickformat=",d", fixedrange=False, zeroline=False),
        yaxis=dict(categoryorder="array",
                   categoryarray=[f"Later · {pair.late.strand}", f"Earlier · {pair.early.strand}"],
                   fixedrange=True, showgrid=False, zeroline=False),
        hovermode="closest",
    )
    return fig
