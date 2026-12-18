"""Genome viewer-inspired presentation constants shared across workspaces.

Colors encode distinct visual categories; they never modify biological records,
coordinates, classifications, support counts or matching scores.
"""
from __future__ import annotations

import hashlib

# Preserve the original Genome viewer's colors exactly.
SV_COLORS = {"DEL":"#d62728", "DUP":"#1f77b4", "INV":"#ff7f0e",
             "BND":"#9467bd", "INS":"#2ca02c", "UNK":"#7f7f7f"}
HP_COLORS = {"Aggregate":"#444444", "Unphased":"#8c8c8c", "HP1":"#e377c2",
             "HP2":"#17becf", "Tumour":"#e6550d", "Normal":"#3182bd"}
CN_SEGMENT = "#0b3d91"
CN_BASELINE = "#9aa5b1"
PLOT_BACKGROUND = "#ffffff"
PLOT_TEXT = "#333333"
REVERSE_OUTLINE = "#263746"
SELECTED_OUTLINE = "#111827"
GRID = "#dce2e5"
MUTED = "#7f7f7f"

TRACK_COLORS = {
    "Genes": SV_COLORS["BND"],
    "Regulatory intervals": SV_COLORS["INV"],
    "Classifier feature intervals": SV_COLORS["INS"],
}
GRAPH_COLORS = {
    "sequence": CN_SEGMENT,
    "concordant": CN_BASELINE,
    "discordant": SV_COLORS["DEL"],
    "source": SV_COLORS["BND"],
}
EVIDENCE_COLORS = {
    "present": SV_COLORS["DUP"],
    "discrepancy": SV_COLORS["DEL"],
    "observed_partner": SV_COLORS["INS"],
    "sa_only": SV_COLORS["BND"],
    "no_candidate": SV_COLORS["INV"],
    "unavailable": MUTED,
}
MATCH_COLORS = {
    "exact": SV_COLORS["INS"],
    "near": SV_COLORS["INV"],
    "orientation_discordant": SV_COLORS["DEL"],
}

# Fixed assignment for the standard human chromosomes. Related shades are
# extended from the original viewer palette; labels/hover are authoritative.
# Do not choose colors by the current chromosome subset or encounter order.
CHROMOSOME_COLORS = dict(zip(
    [str(n) for n in range(1,23)] + ["X","Y","MT"],
    (
        SV_COLORS["DUP"], SV_COLORS["INV"], SV_COLORS["INS"],
        SV_COLORS["DEL"], SV_COLORS["BND"], "#8c564b", "#be3b83",
        CN_SEGMENT, "#9a8700", HP_COLORS["HP2"], HP_COLORS["HP1"], "#176d3c",
        "#bb5a16", "#5254a3", "#a57b22", "#16827c", "#a11c42",
        "#448fb9", "#d4a72c", "#59452f", "#64748b", "#e76f51",
        "#62408c", "#848484", "#475569",
    ),
    strict=True,
))
COLORS = tuple(CHROMOSOME_COLORS.values())


def chromosome_color(chromosome: str) -> str:
    """Return a stable display color, also for nonstandard contig names.

    Prefix aliases are visual only: the original contig key is not changed.
    Unrecognized names use a deterministic hash, not Python's randomized hash.
    """
    raw = str(chromosome)
    name = raw[3:] if raw.lower().startswith("chr") else raw
    name = name.upper()
    if name == "M":
        name = "MT"
    if name in CHROMOSOME_COLORS:
        return CHROMOSOME_COLORS[name]
    return COLORS[int.from_bytes(hashlib.sha256(raw.encode("utf-8")).digest()[:4],"big") % len(COLORS)]


def chromosome_palette(chromosomes):
    return {c: chromosome_color(c) for c in sorted(set(chromosomes))}


def overlap_colorscale():
    """Sequential blue scale (0 to 1); fixed endpoints across comparisons."""
    return [[0,"#eef1f6"],[.5,"#79afd8"],[1,CN_SEGMENT]]


def exact_colorscale():
    """Categorical no-match versus exact match, with a split at 0.5."""
    return [[0,"#eef1f6"],[.4999,"#eef1f6"],[.5,MATCH_COLORS["exact"]],[1,MATCH_COLORS["exact"]]]


def cn_colorscale():
    """Continuous blue copy-number intensity; numeric colorbar retained."""
    return [[0,"#dbe9f5"],[.5,SV_COLORS["DUP"]],[1,CN_SEGMENT]]


def plot_style():
    """Fresh common layout colors for white-background genomic charts."""
    return dict(paper_bgcolor=PLOT_BACKGROUND,plot_bgcolor=PLOT_BACKGROUND,
                font=dict(color=PLOT_TEXT,size=12),colorway=list(SV_COLORS.values())+[
                    HP_COLORS["HP1"],HP_COLORS["HP2"],CN_SEGMENT])
