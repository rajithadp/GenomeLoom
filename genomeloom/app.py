"""
GenomeLoom - gTrack-style viewer for wf-human-variation outputs.

    genomeloom

Point it at a wf-human-variation output folder (recommended: no upload limit,
low memory, files are streamed and filtered to the windows you ask for), or
upload individual files.
"""
import glob
import hashlib
import os
import re

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from plotly.subplots import make_subplots

try:
    from genomeloom import tracks as T
except ImportError:                      # started straight from a source checkout (not installed)
    import sys
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    from genomeloom import tracks as T

# Keep the landing page and independent workspaces free of genome-viewer inputs.
from genomeloom.home_view import GENOMELOOM_LOGO, WORKSPACES, show_home

st.set_page_config(
    page_title="GenomeLoom",
    page_icon=str(GENOMELOOM_LOGO) if GENOMELOOM_LOGO.is_file() else "🧬",
    layout="wide",
)

with st.sidebar:
    if GENOMELOOM_LOGO.is_file():
        icon, name = st.columns([1, 5], gap="small")
        with icon:
            st.image(str(GENOMELOOM_LOGO), width=36)
        with name:
            st.markdown("**GenomeLoom**")
    else:
        st.markdown("**GenomeLoom**")
view_mode = st.sidebar.radio("Workspace", WORKSPACES, key="workspace_mode")
if view_mode == "Home":
    show_home()
    st.stop()
if view_mode == "ecDNA analysis":
    from genomeloom.analysis_view import show_analysis

    show_analysis()
    st.stop()
if view_mode == "Amplicon Explorer":
    from genomeloom.amplicon_view import show_amplicon_explorer

    show_amplicon_explorer()
    st.stop()

from genomeloom.visual_style import SV_COLORS, HP_COLORS, CN_SEGMENT, CN_BASELINE
CACHE_DIR = os.path.join(os.path.expanduser("~"), ".cache", "genomeloom")

# Output names of wf-human-variation (germline) and wf-somatic-variation (tumour/normal),
# relative to the output folder. First existing match wins.
PATTERNS = {
    "sv":    ["{a}.wf_sv.vcf.gz", "{a}.wf-somatic-sv.vcf.gz"],
    "cnv":   ["{a}.wf_cnv.vcf.gz"],
    "depth": ["{a}.regions.bed.gz", "{a}_tumor.regions.bed.gz", "{a}/qc/coverage/{a}_tumor.regions.bed.gz"],
    "depth_normal": ["{a}_normal.regions.bed.gz", "{a}/qc/coverage/{a}_normal.regions.bed.gz"],
    "meth":  ["{a}.wf_mods.bedmethyl.gz"],
    "unphased": ["{a}.wf_mods.ungrouped.bedmethyl.gz"],
    "hp1":   ["{a}.wf_mods.1.bedmethyl.gz"],
    "hp2":   ["{a}.wf_mods.2.bedmethyl.gz"],
    "tumour": ["{a}.wf-somatic-mod.tumor.bedmethyl.gz"],
    "normal": ["{a}.wf-somatic-mod.normal.bedmethyl.gz"],
}
METH_TRACKS = [("Aggregate", "meth"), ("Unphased", "unphased"), ("HP1", "hp1"), ("HP2", "hp2"), ("Tumour", "tumour"), ("Normal", "normal")]
ALIAS_RE = re.compile(r"^(.+?)(?:\.wf_|\.wf-somatic|_tumor\.regions|\.regions\.bed)")


# ---------------------------------------------------------------------------
# Input handling
# ---------------------------------------------------------------------------
def save_upload(up) -> str | None:
    """Write an upload to a content-addressed path, so caching keys stay stable across reruns."""
    if up is None:
        return None
    data = up.getvalue()
    h = hashlib.sha1(data).hexdigest()[:12]
    os.makedirs(CACHE_DIR, exist_ok=True)
    path = os.path.join(CACHE_DIR, f"{h}_{os.path.basename(up.name)}")
    if not os.path.exists(path):
        with open(path, "wb") as fh:
            fh.write(data)
    return path


def file_key(path):
    """(path, mtime, size): cache invalidates when the file changes."""
    if not path:
        return None
    st_ = os.stat(path)
    return (path, st_.st_mtime, st_.st_size)


DEFAULT_REGIONS = "chr8:122,000,000-134,000,000\nchr14:104,500,000-106,500,000"
ss = st.session_state
ss.setdefault("regions", DEFAULT_REGIONS)
ss.setdefault("history", [])
ss.setdefault("nav", 0)
if "pending_region" in ss:                      # set by a click / jump on the previous run
    new = ss.pop("pending_region")
    if new != ss["regions"]:
        if not ss.pop("pending_is_back", False):
            ss["history"].append(ss["regions"])
        ss["regions"] = new


def navigate(region: str, back: bool = False):
    ss["pending_region"] = region
    ss["pending_is_back"] = back
    ss["nav"] += 1                              # fresh chart key, so the old selection is dropped
    st.rerun()


with st.sidebar:
    st.header("Data")
    mode = st.radio("Source", ["Output folder", "Upload files"], horizontal=True,
                    help="Folder mode has no size limit and streams large files.")
    paths = {k: None for k in PATTERNS}
    paths["genes"] = None
    paths["truth"] = None
    paths["cyto"] = None

    if mode == "Output folder":
        folder = st.text_input("wf-human-variation output folder", value="test_data")
        found = sorted({m.group(1) for p in os.listdir(folder)
                        for m in [ALIAS_RE.match(p)] if m}) if os.path.isdir(folder) else []
        if found:
            alias = st.selectbox("Sample (alias)", found)
            for k, pats in PATTERNS.items():
                hits = [os.path.join(folder, p.format(a=alias)) for p in pats]
                paths[k] = next((h for h in hits if os.path.exists(h)), None)
            st.caption("Found: " + (", ".join(k for k, v in paths.items() if v) or "nothing"))
        else:
            st.warning("No wf-human-variation / wf-somatic-variation outputs in that folder.")
        alt_cn = st.text_input("Other CN segments (optional BED: chrom start end cn)", value="",
                               help="e.g. QDNAseq segments or your own caller. Overrides the CNV VCF.")
        if alt_cn.strip() and os.path.exists(alt_cn.strip()):
            paths["cnv"] = alt_cn.strip()
        default_gtf = next(iter(sorted(glob.glob(os.path.join(folder, "*.gtf*")) +
                                   glob.glob(os.path.join(folder, "*.bed12*")))), "")
        gene_path = st.text_input("Gene annotation (GTF or BED12)", value=default_gtf,
                                  help="GENCODE 'basic' GTF recommended. Parsed once, then cached.")
        paths["genes"] = gene_path.strip() if gene_path.strip() and os.path.exists(gene_path.strip()) else None
        default_cyto = next(iter(sorted(glob.glob(os.path.join(folder, "cytoBand*")))), "")
        cyto_path = st.text_input("Cytobands (optional, UCSC cytoBand.txt.gz)", value=default_cyto,
                                  help="Shades centromeres and heterochromatin, where reads can't map.")
        paths["cyto"] = cyto_path.strip() if cyto_path.strip() and os.path.exists(cyto_path.strip()) else None
        alt_depth = st.text_input("Other depth file (optional bedGraph)", value="")
        if alt_depth.strip() and os.path.exists(alt_depth.strip()):
            paths["depth"] = alt_depth.strip()
        alt_norm = st.text_input("Matched-normal depth (optional, for tumour/normal ratio)", value="")
        if alt_norm.strip() and os.path.exists(alt_norm.strip()):
            paths["depth_normal"] = alt_norm.strip()
        truth = st.text_input("Comparison SV VCF (optional, e.g. a truth set)", value="",
                              help="Drawn as grey dashed arcs, to compare calls against.")
        if truth.strip() and os.path.exists(truth.strip()):
            paths["truth"] = truth.strip()
    else:
        paths["sv"] = save_upload(st.file_uploader("SV VCF (wf_sv.vcf.gz)", type=["vcf", "gz"]))
        paths["cnv"] = save_upload(st.file_uploader("CN: wf_cnv.vcf.gz or BED (chrom start end cn)",
                                                    type=["vcf", "gz", "bed", "bedgraph", "txt"]))
        paths["depth"] = save_upload(st.file_uploader("Depth: regions.bed.gz / bedGraph",
                                                      type=["bed", "gz", "bedgraph"]))
        paths["meth"] = save_upload(st.file_uploader("bedMethyl (aggregate)", type=["bed", "gz", "bedmethyl"]))
        paths["unphased"] = save_upload(st.file_uploader("bedMethyl unphased / ungrouped (optional)",
                                                         type=["bed", "gz", "bedmethyl"]))
        paths["hp1"] = save_upload(st.file_uploader("bedMethyl HP1 (optional)", type=["bed", "gz", "bedmethyl"]))
        paths["hp2"] = save_upload(st.file_uploader("bedMethyl HP2 (optional)", type=["bed", "gz", "bedmethyl"]))
        paths["genes"] = save_upload(st.file_uploader("Gene annotation (GTF / BED12)", type=["gtf", "gz", "bed"]))
        paths["depth_normal"] = save_upload(st.file_uploader("Matched-normal depth (optional)",
                                                             type=["bed", "gz", "bedgraph"]))
        paths["tumour"] = save_upload(st.file_uploader("bedMethyl tumour (optional)", type=["bed", "gz", "bedmethyl"]))
        paths["normal"] = save_upload(st.file_uploader("bedMethyl normal (optional)", type=["bed", "gz", "bedmethyl"]))
        paths["truth"] = save_upload(st.file_uploader("Comparison SV VCF (optional)", type=["vcf", "gz"]))
        paths["cyto"] = save_upload(st.file_uploader("Cytobands (optional, UCSC cytoBand.txt.gz)",
                                                     type=["txt", "gz"]))

    st.header("Windows")
    region_text = st.text_area(
        "One or more regions (gTrack multi-window)", key="regions",
        help="chr:start-end, one per line or comma-separated. 1.2e6 notation works. "
             "'chr8' and '8' are treated as the same chromosome. "
             "Click a junction, gene or point in the plot to zoom there.")
    b1, b2, b3 = st.columns(3)
    back_clicked = b1.button("◀ Back", disabled=not ss["history"], use_container_width=True)
    out_clicked = b2.button("Zoom out", use_container_width=True)
    reset_clicked = b3.button("Reset", use_container_width=True)
    zoom_pad = st.number_input("Zoom padding around a click (bp)", 1_000, 5_000_000, 50_000, step=10_000)

    with st.expander("Junctions", expanded=True):
        pass_only = st.checkbox("PASS only", value=True)
        min_support = st.number_input("Min supporting reads", 0, 1000, 5)
        show_types = st.multiselect("SV types", list(SV_COLORS)[:-1], default=["DEL", "DUP", "INV", "BND", "INS"])
        min_len = st.number_input("Min SV length (bp, intra-chromosomal)", 0, 10_000_000, 1_000, step=1_000)
        arc_scale = st.slider("Arc height (CN units)", 0.5, 10.0, 2.5, 0.5)
        max_junctions = st.number_input("Max junctions drawn (highest support first)", 10, 5000, 300, step=50,
                                        help="Keeps busy genomes (chromothripsis, many BNDs) readable and fast.")

    with st.expander("Copy number", expanded=True):
        ploidy = st.number_input("Baseline ploidy", 1.0, 8.0, 2.0, 1.0)
        diploid_depth = st.number_input("Depth at baseline ploidy (0 = genome-wide median)", 0.0, 1000.0, 0.0,
                                        help="0 estimates it once from the whole depth file (autosomes). "
                                             "Set it by hand for aneuploid tumours where the median "
                                             "isn't the baseline-ploidy depth.")
        use_ratio = st.checkbox("Use tumour/normal depth ratio", value=True,
                                disabled=not paths.get("depth_normal"),
                                help="Needs a matched-normal depth file with the same bins.")
        cn_cap = st.number_input("Y-axis max (0 = auto)", 0.0, 200.0, 0.0)
        y_scale = st.radio("Y scale", ["Linear", "Square root", "Log2(CN+1)"], horizontal=True,
                           help="Non-linear scales keep CN 1-3 readable next to high-level amplicons.")
        n_bins = st.slider("Coverage points per view", 100, 3000, 800, 100)

    with st.expander("Genes", expanded=True):
        gene_types = st.multiselect("Gene types", ["protein_coding", "lncRNA", "IG/TR genes", "other"],
                                    default=["protein_coding", "IG/TR genes"])
        highlight_txt = st.text_input("Always label these genes", value="MYC",
                                      help="Comma-separated. Genes containing a breakpoint are always "
                                           "labelled and drawn in red.")
        label_limit = st.slider("Label all genes when fewer than", 10, 300, 80, 10)
        max_gene_rows = st.slider("Max gene rows", 1, 12, 5)
        dense_threshold = st.number_input("Density mode above (genes in view)", 50, 5000, 300, step=50,
                                          help="Wider views draw only flagged genes plus a gene-density strip.")

    with st.expander("Methylation", expanded=True):
        available = [lab for lab, k in METH_TRACKS if paths.get(k)]
        preferred = [lab for lab in available if lab in ("HP1", "HP2", "Unphased", "Tumour", "Normal")] or available
        meth_tracks = st.multiselect("Tracks", [lab for lab, _ in METH_TRACKS], default=preferred)
        mod_code = st.selectbox("Modification", ["m", "h"], format_func={"m": "5mC", "h": "5hmC"}.get)
        min_cov = st.number_input("Min valid coverage per CpG", 1, 200, 5)
        meth_bins = st.slider("Methylation points per view", 100, 3000, 1000, 100)
        diff_range = st.slider("HP1 − HP2 axis (± points)", 5, 100, 30, 5,
                               help="Fixed scale, so small differences are not magnified. "
                                    "Bars beyond it are clipped at the edge; hover shows the true value.")
        show_diff = st.checkbox("Show HP1 − HP2 difference track", value=True,
                                help="Appears when both haplotype tracks are selected. Bars point up where "
                                     "HP1 is more methylated, down where HP2 is. Bins with fewer than 2 CpGs "
                                     "in either haplotype are left out.")


# ---------------------------------------------------------------------------
# Cached loaders (keyed on file path + mtime + region text)
# ---------------------------------------------------------------------------
@st.cache_data(show_spinner="Reading SV VCF…")
def load_sv(key, pass_only, min_support):
    return T.parse_sv_vcf(key[0], pass_only=pass_only, min_support=min_support)


@st.cache_data(show_spinner="Reading CN segments…")
def load_cn(key, region_text):
    return T.read_cn_segments(key[0], T.parse_windows(region_text))


@st.cache_data(show_spinner="Reading depth…")
def load_depth(key, region_text):
    return T.read_depth(key[0], T.parse_windows(region_text))


@st.cache_data(show_spinner="Reading bedMethyl (streaming)…")
def load_meth(key, region_text, mod_code, min_cov):
    return T.read_bedmethyl(key[0], T.parse_windows(region_text), mod_code, min_cov)


@st.cache_data(show_spinner="Estimating genome-wide median depth (once)…")
def load_median_depth(key):
    return T.genome_median_depth(key[0])


@st.cache_data(show_spinner="Reading cytobands…")
def load_cyto(key):
    return T.read_cytobands(key[0])


@st.cache_data(show_spinner="Parsing gene annotation (once)…")
def load_genes(key):
    g, e = T.read_genes(key[0])
    return T.prepare_genes(g), e


def type_group(t: str) -> str:
    if t == "protein_coding" or t == "lncRNA":
        return t
    if t.startswith(("IG_", "TR_")):
        return "IG/TR genes"
    return "other"


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
st.title("🧬 GenomeLoom")
st.caption("Copy-number segments with SV junctions drawn as arcs between breakpoints, "
           "plus haplotype-resolved methylation. Built for wf-human-variation outputs.")

try:
    wins = T.parse_windows(region_text)
except ValueError as e:
    st.error(str(e))
    st.stop()

if back_clicked and ss["history"]:
    navigate(ss["history"].pop(), back=True)
if out_clicked:
    navigate(T.zoom_windows(wins, 3.0))
if reset_clicked:
    navigate(DEFAULT_REGIONS)

if not any(paths.values()):
    st.info("Choose an output folder or upload files in the sidebar. "
            "No data yet? Run `genomeloom-demo` to make a demo folder.")
    st.stop()

# --- load ---
sv = load_sv(file_key(paths["sv"]), pass_only, min_support) if paths["sv"] else pd.DataFrame()
if not sv.empty:
    keep = sv["svtype"].isin(show_types)
    intra = sv["chrom2"].astype(str).map(T.norm_chrom) == sv["chrom1"].map(T.norm_chrom)
    short = intra & (sv["svlen"].fillna(np.inf) < min_len) & (sv["svtype"] != "INS")
    sv = sv[keep & ~short]

cn_raw = load_cn(file_key(paths["cnv"]), region_text) if paths["cnv"] else pd.DataFrame()

def coverage_cn(text: str) -> pd.DataFrame:
    """Depth bins inside the regions in `text`, with a coverage-derived CN estimate (cn_est)."""
    d = load_depth(file_key(paths["depth"]), text) if paths["depth"] else pd.DataFrame()
    if d.empty:
        return d
    dd = diploid_depth or load_median_depth(file_key(paths["depth"]))
    if not np.isfinite(dd) or dd <= 0:              # e.g. no autosomes in the file
        dd = float(d["depth"].median())
    d = d.assign(cn_est=ploidy * d["depth"] / dd)
    if use_ratio and paths.get("depth_normal"):
        dn = load_depth(file_key(paths["depth_normal"]), text)
        med_n = load_median_depth(file_key(paths["depth_normal"]))
        if not dn.empty and np.isfinite(med_n) and med_n > 0:
            d = T.tumour_normal_cn(d, dn, dd, med_n, ploidy)
    return d


depth = coverage_cn(region_text)
# a padded copy for arc-end lookups: a zoomed window may hold only one flank bin
depth_flank = coverage_cn(T.padded_regions(wins, 1_000_000)) if not depth.empty else depth
cov_pts = pd.DataFrame()
if not depth.empty:
    cov_pts = T.rebin(depth, wins, "cn_est", n_bins=n_bins)
    cn_raw = T.refine_cn_from_depth(cn_raw, depth)    # caller gave no CN -> use coverage
cn_segs = T.fill_baseline(cn_raw, wins, ploidy) if paths["cnv"] else pd.DataFrame()
if not cn_segs.empty and (cn_segs["cn_source"] == "guess").any():
    st.caption("⚠️ Some CNV calls have no copy-number value and no depth file to estimate it; "
               "drawn as DEL=1 / DUP=3.")

meth = {}
for label, k in METH_TRACKS:
    if label in meth_tracks and paths[k]:
        m = load_meth(file_key(paths[k]), region_text, mod_code, min_cov)
        if not m.empty:
            meth[label] = T.rebin(m, wins, "pct", n_bins=meth_bins, weight_col="valid_cov",
                                  break_gap=4)       # no line across stretches without CpG data

if ({"HP1", "HP2"} & set(meth) and (paths.get("meth") or paths.get("unphased"))
        and not {"Aggregate", "Unphased"} & set(meth_tracks)):
    st.caption("ℹ️ HP1 / HP2 only hold reads that carry a haplotype tag. Stretches the caller couldn't "
               "phase (e.g. no heterozygous SNVs, loss of heterozygosity) are empty there; add the "
               "Aggregate (or Unphased) track under Methylation to see them.")

# tell the user when the coverage is too coarse for the window (e.g. 50 kb bins, 100 kb view)
if not depth.empty:
    bin_bp = float((depth["end"] - depth["start"]).median())
    sparse = [w for w in wins if w.width / bin_bp < 12]
    if sparse:
        st.caption(f"ℹ️ Coverage bins are {bin_bp/1e3:,.0f} kb, so {sparse[0].label()} holds only "
                   f"~{sparse[0].width / bin_bp:.0f} bins. Copy-number changes smaller than a few bins "
                   "won't show; finer bins need mosdepth re-run on the BAM (e.g. --by 1000).")

# --- y range / scale for the CN panel ---
TF = {"Linear": lambda v: np.asarray(v, dtype=float),
      "Square root": lambda v: np.sqrt(np.maximum(np.asarray(v, dtype=float), 0)),
      "Log2(CN+1)": lambda v: np.log2(np.maximum(np.asarray(v, dtype=float), 0) + 1)}[y_scale]


def tf1(v):
    return float(TF([v])[0])


has_cn = not cn_segs.empty or not cov_pts.empty
y_default = ploidy if has_cn else 0.0
cn_top = T.cn_axis_top(cn_segs, cov_pts, ploidy)
# everything in the CN panel is drawn in transformed units; hovers show the real CN
arc_t = arc_scale * (tf1(cn_top) / cn_top if y_scale != "Linear" else 1.0)
ymax_cn = cn_cap if cn_cap > 0 else None
ymax = tf1(ymax_cn) if ymax_cn else tf1(cn_top) + 2.2 * arc_t
cn_plot = cn_segs.assign(cn=TF(cn_segs["cn"])) if not cn_segs.empty else None

# with no CN segments, arc ends attach to the coverage-derived CN beside each breakpoint
cov_plot = None
if not depth_flank.empty and "cn_est" in depth_flank:
    cov_plot = depth_flank[["chrom", "start", "end"]].assign(cn_est=TF(depth_flank["cn_est"]))
geo = T.junction_geometry(sv, wins, cn_plot, tf1(y_default), arc_t, cov=cov_plot)

n_junc = len(geo["arcs"]) + len(geo["stubs"])
if n_junc > max_junctions:
    ranked = sorted(geo["arcs"] + geo["stubs"],
                    key=lambda j: -(0 if pd.isna(j["support"]) else j["support"]))[:max_junctions]
    keep_ids = {id(j) for j in ranked}
    geo["arcs"] = [j for j in geo["arcs"] if id(j) in keep_ids]
    geo["stubs"] = [j for j in geo["stubs"] if id(j) in keep_ids]
    st.caption(f"Showing the {max_junctions} best-supported of {n_junc} junctions in view "
               "(raise the limit under Junctions, or zoom in).")

truth_geo = None
if paths.get("truth"):
    tsv = load_sv(file_key(paths["truth"]), False, 0)
    if not tsv.empty:
        truth_geo = T.junction_geometry(tsv, wins, cn_plot, tf1(y_default), arc_t * 1.15, cov=cov_plot)

genes_all, exons_all, glay = None, None, None
if paths["genes"]:
    try:
        genes_all, exons_all = load_genes(file_key(paths["genes"]))
    except Exception as e:                      # bad file shouldn't kill the whole view
        st.warning(f"Couldn't read gene annotation: {e}")
if genes_all is not None:
    bps = []
    if not sv.empty:
        bps = [(r.chrom1, r.pos1) for r in sv.itertuples(index=False)]
        bps += [(r.chrom2, r.pos2) for r in sv.itertuples(index=False) if isinstance(r.chrom2, str)]
    highlight = {x.strip().upper() for x in highlight_txt.split(",") if x.strip()}
    # type filter, but breakpoint-hit and highlighted genes are always shown (e.g. PVT1 is lncRNA)
    in_view = genes_all[T.overlaps_any(genes_all, wins)]
    keep = (in_view["type"].map(type_group).isin(gene_types)
            | in_view["name"].str.upper().isin(highlight)
            | T.breakpoint_hits(in_view, bps))
    gsel = in_view[keep]
    glay = T.gene_layout(gsel, exons_all, wins, bps, highlight,
                         label_limit=label_limit, max_rows=max_gene_rows, dense_threshold=dense_threshold)
    if glay["n_genes"] == 0:
        glay = None

# ---------------------------------------------------------------------------
# Figure
# ---------------------------------------------------------------------------
meth_diff = (T.meth_difference(meth["HP1"], meth["HP2"])
             if show_diff and "HP1" in meth and "HP2" in meth else pd.DataFrame())
lower = (["genes"] if glay else []) + (["meth"] if meth else []) + (["diff"] if not meth_diff.empty else [])
# the top panel holds CN, junctions and coverage; drop it when it would be empty
show_top = (has_cn or bool(geo["arcs"] or geo["stubs"] or geo["ins"])
            or bool(truth_geo and truth_geo["arcs"]) or not lower)
panels = (["cn"] if show_top else []) + lower
ROW = {p: i + 1 for i, p in enumerate(panels)}
gene_h = 0.07 + 0.045 * ((glay["n_rows"] + (1.2 if glay["density"] is not None else 0)) if glay else 0)
heights = {"cn": 0.6, "genes": gene_h, "meth": 0.28, "diff": 0.14}
n_rows = len(panels)
fig = make_subplots(rows=n_rows, cols=1, shared_xaxes=True, vertical_spacing=0.035,
                    row_heights=[heights[p] for p in panels])

# click targets: trace index -> one region string (or None) per point
targets = {}


def add(trace, row, tg=None):
    if tg is not None:
        targets[len(fig.data)] = tg
    fig.add_trace(trace, row=row, col=1)


def around(chrom, pos, pad=None):
    pad = zoom_pad if pad is None else pad
    return f"{chrom}:{max(0, int(pos - pad)):,}-{int(pos + pad):,}"

# 1a. coverage-derived CN estimate (grey dots, like gTrack's binned coverage)
if not cov_pts.empty:
    add(go.Scattergl(
        x=cov_pts["x"], y=np.minimum(TF(cov_pts["cn_est"]), ymax), mode="markers",
        marker=dict(size=3, color="rgba(120,120,120,0.45)"), name="Coverage (est. CN)",
        customdata=cov_pts[["chrom", "pos", "cn_est"]].values.tolist(),
        hovertemplate="%{customdata[0]}:%{customdata[1]:,.0f}<br>est. CN %{customdata[2]:.2f}<extra></extra>",
    ), 1, [None if pd.isna(p) else around(c, p) for c, p in zip(cov_pts["chrom"], cov_pts["pos"])])

# 1b. CN segments (horizontal bars at integer CN)
if not cn_segs.empty:
    for called, color, width, name in [(False, CN_BASELINE, 3, "Baseline"), (True, CN_SEGMENT, 6, "CN segment")]:
        s = cn_segs[cn_segs["called"] == called]
        if s.empty:
            continue
        xs, ys, cd, tg = [], [], [], []
        for r in s.itertuples(index=False):
            pad = max(zoom_pad, 0.2 * (r.end - r.start))
            reg = f"{r.chrom}:{max(0, int(r.start - pad)):,}-{int(r.end + pad):,}"
            tg += [reg, reg, None]
            x0, x1 = T.to_global(wins, r.chrom, [r.start, r.end])
            xs += [x0, x1, None]
            ys += [tf1(r.cn), tf1(r.cn), None]
            cd += [[r.chrom, r.start, r.end, r.cn, r.cn_source]] * 2 + [[None] * 5]
        add(go.Scatter(
            x=xs, y=ys, mode="lines", line=dict(color=color, width=width), name=name,
            customdata=cd, hovertemplate="%{customdata[0]}:%{customdata[1]:,}-%{customdata[2]:,}"
                                         "<br>CN %{customdata[3]} (%{customdata[4]})<extra></extra>",
        ), 1, tg)

# 1c. junction arcs, one trace per SV type (None-separated for speed)
for svtype in SV_COLORS:
    arcs = [a for a in geo["arcs"] if a["svtype"] == svtype]
    if not arcs:
        continue
    xs, ys = [], []
    for a in arcs:
        xs += list(a["xs"]) + [None]
        ys += list(a["ys"]) + [None]
    fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", hoverinfo="skip", legendgroup=svtype,
                             line=dict(color=SV_COLORS[svtype], width=2), name=svtype), row=1, col=1)
    # hover handles at the top of each arc
    add(go.Scatter(
        x=[a["xm"] for a in arcs], y=[a["ym"] for a in arcs], mode="markers", showlegend=False,
        legendgroup=svtype, marker=dict(size=7, color=SV_COLORS[svtype], line=dict(color="white", width=1)),
        customdata=[[a["id"], a["a"], a["b"], a["support"],
                     "" if pd.isna(a["svlen"]) else f"{int(a['svlen']):,} bp"] for a in arcs],
        hovertemplate=f"<b>{svtype}</b> %{{customdata[0]}}<br>%{{customdata[1]}} ↔ %{{customdata[2]}}"
                      "<br>support %{customdata[3]}  %{customdata[4]}<br><i>click to zoom</i><extra></extra>",
    ), 1, [T.junction_region(a["c1"], a["p1"], a["c2"], a["p2"], zoom_pad) for a in arcs])

# 1c'. comparison set (e.g. truth) as grey dashed arcs, slightly taller than the calls
if truth_geo and truth_geo["arcs"]:
    xs, ys = [], []
    for a in truth_geo["arcs"]:
        xs += list(a["xs"]) + [None]
        ys += list(a["ys"]) + [None]
    fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", hoverinfo="skip", name="Comparison set",
                             line=dict(color="rgba(90,90,90,0.7)", width=1.5, dash="dash")), row=1, col=1)

# 1d. junctions whose partner is outside every window: stub + label
if geo["stubs"]:
    xs, ys = [], []
    for s in geo["stubs"]:
        xs += [s["x"], s["x"], None]
        ys += [s["y0"], s["y1"], None]
    fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", hoverinfo="skip", showlegend=False,
                             line=dict(color="#555", width=1.5, dash="dot")), row=1, col=1)
    add(go.Scatter(
        x=[s["x"] for s in geo["stubs"]], y=[s["y1"] for s in geo["stubs"]], mode="markers+text",
        marker=dict(symbol="triangle-up", size=9, color=[SV_COLORS.get(s["svtype"], "#777") for s in geo["stubs"]]),
        text=["→ " + s["partner"].split(" ")[0] for s in geo["stubs"]], textposition="middle right",
        textfont=dict(size=10, color="#444"), showlegend=False,
        customdata=[[s["svtype"], s["id"], s["a"], s["b"], s["support"]] for s in geo["stubs"]],
        hovertemplate="<b>%{customdata[0]}</b> %{customdata[1]}<br>%{customdata[2]} ↔ %{customdata[3]}"
                      "<br>support %{customdata[4]} (partner outside view)"
                      "<br><i>click to show both ends</i><extra></extra>",
    ), 1, [T.junction_region(s["c1"], s["p1"], s["c2"], s["p2"], zoom_pad) for s in geo["stubs"]])

# 1e. insertions: small ticks on the CN line
if geo["ins"] and "INS" in show_types:
    add(go.Scatter(
        x=[i["x"] for i in geo["ins"]], y=[i["y"] for i in geo["ins"]], mode="markers",
        marker=dict(symbol="triangle-down", size=9, color=SV_COLORS["INS"]), name="INS (point)",
        customdata=[[i["id"], f"{i['chrom']}:{int(i['pos']):,}",
                     "" if pd.isna(i["svlen"]) else int(i["svlen"]), i["support"]] for i in geo["ins"]],
        hovertemplate="<b>INS</b> %{customdata[0]}<br>%{customdata[1]}<br>%{customdata[2]} bp, "
                      "support %{customdata[3]}<extra></extra>",
    ), 1, [around(i["chrom"], i["pos"]) for i in geo["ins"]])

# 2. methylation, binned weighted mean of percent modified
for label, df in meth.items():
    add(go.Scattergl(
        x=df["x"], y=df["pct"], mode="lines+markers", name=f"{label} %{'5mC' if mod_code == 'm' else '5hmC'}",
        line=dict(color=HP_COLORS[label], width=1.2), marker=dict(size=3),
        customdata=df[["chrom", "pos", "n"]].values.tolist(),
        hovertemplate=f"{label}: %{{y:.1f}}%<br>%{{customdata[0]}}:%{{customdata[1]:,.0f}}"
                      "<br>%{customdata[2]} CpGs<extra></extra>",
    ), ROW["meth"], [None if pd.isna(p) else around(c, p) for c, p in zip(df["chrom"], df["pos"])])

# 2b. HP1 - HP2 difference: bars up (pink) where HP1 is more methylated, down (cyan) where HP2 is
if not meth_diff.empty:
    d = meth_diff
    bw = (d["x"].diff().abs().median() or 1) * 0.9
    add(go.Bar(
        x=d["x"], y=d["diff"], width=bw, showlegend=False,
        marker=dict(color=[HP_COLORS["HP1"] if v >= 0 else HP_COLORS["HP2"] for v in d["diff"]], line_width=0),
        customdata=d[["chrom", "pos", "n"]].values.tolist(),
        hovertemplate="HP1 − HP2: %{y:+.1f} points<br>%{customdata[0]}:%{customdata[1]:,.0f}"
                      "<br>%{customdata[2]} CpGs (fewer of the two)<extra></extra>",
    ), ROW["diff"], [None if pd.isna(p) else around(c, p) for c, p in zip(d["chrom"], d["pos"])])

# genes: intron line, thick exons, labels (red = gene contains a breakpoint)
if glay:
    gr = ROW["genes"]
    for grp, col in [("normal", "#5b6770"), ("hit", "#d62728")]:
        xs, ys = glay["intron"][grp]
        if xs:
            fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", line=dict(color=col, width=1),
                                     hoverinfo="skip", showlegend=False), row=gr, col=1)
        xs, ys = glay["exon"][grp]
        if xs:
            fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", line=dict(color=col, width=9),
                                     hoverinfo="skip", showlegend=False), row=gr, col=1)
    labs = glay["labels"]
    if labs:
        add(go.Scatter(
            x=[l["x"] for l in labs], y=[l["y"] for l in labs], mode="markers+text",
            marker=dict(size=10, opacity=0),
            text=[f"<b>{l['text']}</b>" if l["hit"] else l["text"] for l in labs],
            textposition="middle right", showlegend=False,
            textfont=dict(size=10, color=["#d62728" if l["bp"] else "#0b3d91" if l["hit"] else "#333"
                                          for l in labs]),
            customdata=[[l["name"], l["type"], l["loc"], "yes" if l["bp"] else "no"] for l in labs],
            hovertemplate="<b>%{customdata[0]}</b> (%{customdata[1]})<br>%{customdata[2]}"
                          "<br>breakpoint inside: %{customdata[3]}<br><i>click to zoom</i><extra></extra>",
        ), gr, [l["zoom"] for l in labs])

# gene-density strip (dense mode): bars below the flagged genes
if glay and glay["density"] is not None:
    cx, counts, bw = glay["density"]
    base = -glay["n_rows"] - 0.55
    hmax = max(int(counts.max()), 1)
    fig.add_trace(go.Bar(x=cx, y=0.9 * counts / hmax, base=base, width=bw, name="Gene density",
                         marker=dict(color="rgba(91,103,112,0.55)", line_width=0), showlegend=False,
                         customdata=counts, hovertemplate="%{customdata} genes in bin<extra></extra>"),
                  row=ROW["genes"], col=1)

# breakpoint guide lines through the lower panels (SV-linked gene / methylation changes)
if lower:
    bps = []
    for a in geo["arcs"]:
        bps += list(a["true_x"])                 # true breakpoints, not the widened arc feet
    bps += [s["x"] for s in geo["stubs"]]
    for x in sorted(set(np.round(bps)))[:300]:
        for p in lower:
            fig.add_vline(x=x, line=dict(color="rgba(0,0,0,0.18)", width=1, dash="dot"), row=ROW[p], col=1)

# centromeres / heterochromatin from cytobands
if paths.get("cyto"):
    try:
        for c in T.cyto_shading(load_cyto(file_key(paths["cyto"])), wins):
            cen = c["stain"] == "acen"
            fig.add_vrect(x0=c["x0"], x1=c["x1"], line_width=0, layer="below", row="all", col=1,
                          fillcolor="rgba(214,39,40,0.10)" if cen else "rgba(0,0,0,0.06)")
            if cen:
                fig.add_annotation(x=(c["x0"] + c["x1"]) / 2, y=0.99, xref="x", yref="y domain",
                                   text="cen", showarrow=False, font=dict(size=9, color="#b03030"))
    except Exception as e:
        st.warning(f"Couldn't read cytobands: {e}")

# window gaps + labels
x_end = wins[-1].offset + wins[-1].width
for w0, w1 in zip(wins[:-1], wins[1:]):
    fig.add_vrect(x0=w0.offset + w0.width, x1=w1.offset, fillcolor="rgba(0,0,0,0.06)",
                  line_width=0, row="all", col=1)
for w in wins:
    fig.add_annotation(x=w.offset + w.width / 2, y=1.0, xref="x", yref="paper", yanchor="bottom",
                       text=f"<b>{w.label()}</b>", showarrow=False, font=dict(size=12))

tickvals, ticktext = T.axis_ticks(wins)
fig.update_xaxes(tickvals=tickvals, ticktext=ticktext, range=[0, x_end], showgrid=False)
fig.update_xaxes(title_text="Position (Mb)", row=n_rows, col=1)
if show_top:
    fig.update_yaxes(title_text="Copy number" if has_cn else "Junctions", range=[0, ymax],
                     showticklabels=has_cn, gridcolor="rgba(0,0,0,0.07)", row=1, col=1)
if show_top and y_scale != "Linear" and has_cn:
    ticks = [v for v in [0, 1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256] if tf1(v) <= ymax]
    fig.update_yaxes(tickvals=[tf1(v) for v in ticks], ticktext=[str(v) for v in ticks], row=1, col=1)
if meth:
    fig.update_yaxes(title_text="% methylated", range=[0, 100], row=ROW["meth"], col=1)
if not meth_diff.empty:
    fig.update_yaxes(title_text="HP1−HP2", range=[-diff_range, diff_range], zeroline=True, zerolinecolor="#888",
                     row=ROW["diff"], col=1)
if glay:
    y_lo = -glay["n_rows"] - 0.7 if glay["density"] is not None else -glay["n_rows"] + 0.5
    fig.update_yaxes(title_text="Genes" + (" (flagged + density)" if glay["dense"] else ""),
                     range=[y_lo, 0.85], showticklabels=False,
                     showgrid=False, zeroline=False, row=ROW["genes"], col=1)
fig.update_layout(height=(520 if show_top else 200) + (230 if meth else 0) + (120 if not meth_diff.empty else 0)
                  + (int(60 + 34 * (glay["n_rows"] + (1.2 if glay["density"] is not None else 0))) if glay else 0), margin=dict(l=60, r=20, t=95, b=50),
                  plot_bgcolor="white", hovermode="closest",
                  legend=dict(orientation="h", yanchor="bottom", y=1.07, x=0))

# Jump-to box: works on any Streamlit version
jump_opts = {}
for a in geo["arcs"] + geo["stubs"]:
    jump_opts[f"{a['svtype']} {a['id']}  {a['a']} ↔ {a['b']}"] = \
        T.junction_region(a["c1"], a["p1"], a["c2"], a["p2"], zoom_pad)
if glay:
    for l in glay["labels"]:
        if l["hit"]:
            jump_opts[f"gene {l['name']}  {l['loc']}"] = l["zoom"]
if jump_opts:
    choice = st.selectbox("Zoom to a junction or flagged gene", list(jump_opts), index=None,
                          placeholder="Pick one, or click it in the plot…", key=f"jump_{ss['nav']}")
    if choice:
        navigate(jump_opts[choice])

PLOT_CONFIG = {"displaylogo": False,
               "toImageButtonOptions": {"format": "svg", "filename": "genome_view", "scale": 1}}
event = None
chart_key = f"main_{ss['nav']}"
for kw in ({"width": "stretch"}, {"use_container_width": True}):
    try:
        event = st.plotly_chart(fig, on_select="rerun", selection_mode="points", key=chart_key,
                                config=PLOT_CONFIG, **kw)
        break
    except TypeError:
        continue
else:                       # Streamlit < 1.35: no click events, the jump box still works
    st.plotly_chart(fig, use_container_width=True, config=PLOT_CONFIG)
st.download_button("Download this view as interactive HTML", fig.to_html(include_plotlyjs=True),
                   "genomeloom_view.html", mime="text/html",
                   help="Self-contained page with hover and zoom, for sharing. The camera icon "
                        "in the plot toolbar saves an SVG for figures.")

try:
    points = event["selection"]["points"] if event else []
except (KeyError, TypeError):
    points = []
for p in points:
    tg = targets.get(p.get("curve_number"))
    idx = p.get("point_index", p.get("point_number"))
    if tg is not None and idx is not None and idx < len(tg) and tg[idx]:
        navigate(tg[idx])

# ---------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------
c1, c2, c3 = st.columns(3)
c1.metric("Junctions in view", len(geo["arcs"]) + len(geo["stubs"]))
c2.metric("…with partner outside view", len(geo["stubs"]))
c3.metric("Called CN segments", int(cn_segs["called"].sum()) if not cn_segs.empty else 0)

tab_names = ["Junctions", "CN segments", "Files"] + (["Truth set"] if paths.get("truth") else [])
tab1, tab2, tab3, *tab_truth = st.tabs(tab_names)
with tab1:
    rows = [dict(type=a["svtype"], id=a["id"], end_a=a["a"], end_b=a["b"], support=a["support"],
                 svlen=a["svlen"], partner_in_view=True) for a in geo["arcs"]]
    rows += [dict(type=s["svtype"], id=s["id"], end_a=s["a"], end_b=s["b"], support=s["support"],
                  svlen=s["svlen"], partner_in_view=False) for s in geo["stubs"]]
    jt = pd.DataFrame(rows)
    if genes_all is not None and not jt.empty:
        def _g(end):
            c, p = end.split(" ")[0].rsplit(":", 1)
            return T.genes_at(genes_all, c, float(p.replace(",", "")))
        jt.insert(3, "genes_a", jt["end_a"].map(_g))
        jt.insert(5, "genes_b", jt["end_b"].map(_g))
    st.dataframe(jt, hide_index=True)
    if not jt.empty:
        st.download_button("Download junctions (TSV)", jt.to_csv(sep="\t", index=False), "junctions.tsv")
    st.caption("(L)/(R): the flank kept at each breakend; arcs attach to the CN of that flank.")
with tab2:
    st.dataframe(cn_segs, hide_index=True)
with tab3:
    st.json({k: v for k, v in paths.items()})

# ---------------------------------------------------------------------------
# Calls vs comparison (truth) set, genome-wide
# ---------------------------------------------------------------------------
def _end(c, p):
    return "" if not isinstance(c, str) else f"{c}:{int(p):,}"


def in_view(df):
    if df.empty:
        return pd.Series(dtype=bool)
    a = df.apply(lambda r: not np.isnan(T.to_global(wins, r.chrom1, [r.pos1])[0]), axis=1)
    b = df.apply(lambda r: isinstance(r.chrom2, str)
                 and not np.isnan(T.to_global(wins, r.chrom2, [r.pos2])[0]), axis=1)
    return a | b


if tab_truth:
    with tab_truth[0]:
        tsv_all = load_sv(file_key(paths["truth"]), False, 0)
        q1, q2, q3 = st.columns([1, 1, 2])
        tol = q1.number_input("Breakpoint tolerance (bp)", 0, 1_000_000, 1_000, step=500,
                              help="A call matches when both of its ends are within this distance "
                                   "of a truth junction's ends. SV type is ignored.")
        scope = q2.radio("Scope", ["Whole genome", "Windows in view"], key="truth_scope")
        q3.caption("Calls use the sidebar filters (PASS, support, SV types, min length). The truth "
                   "set uses the same min length, and drops insertions when INS is unticked.")
        calls_c = sv[T.sv_span(sv) >= min_len] if not sv.empty else sv
        truth_c = tsv_all[T.sv_span(tsv_all) >= min_len] if not tsv_all.empty else tsv_all
        if "INS" not in show_types and not truth_c.empty:
            truth_c = truth_c[truth_c["svtype"] != "INS"]
        if scope == "Windows in view":
            calls_c = calls_c[in_view(calls_c)] if not calls_c.empty else calls_c
            truth_c = truth_c[in_view(truth_c)] if not truth_c.empty else truth_c
        if truth_c.empty:
            st.info("No truth-set junctions in scope.")
        else:
            cm, tm, sm = T.compare_sv(calls_c, truth_c, tol=tol)
            pct = lambda v: "–" if pd.isna(v) else f"{100 * v:.0f}%"
            m1, m2, m3, m4, m5 = st.columns(5)
            m1.metric("Matched", sm["matched"])
            m2.metric("Not in truth", sm["not_in_truth"], help="Calls with no truth junction nearby. "
                      "Some may be real: truth sets miss low-VAF and complex events.")
            m3.metric("Missed", sm["missed"])
            m4.metric("Precision", pct(sm["precision"]))
            m5.metric("Recall", pct(sm["recall"]))

            def rows(df, kind):
                return pd.DataFrame({
                    "status": df["status"],
                    "call": df["id"] if kind == "call" else df["call_id"],
                    "truth": df["truth_id"] if kind == "call" else df["id"],
                    "type": df["svtype"],
                    "end_a": [_end(c, p) for c, p in zip(df["chrom1"], df["pos1"])],
                    "end_b": [_end(c, p) for c, p in zip(df["chrom2"], df["pos2"])],
                    "size": T.sv_span(df).replace(np.inf, np.nan),
                    "support": df["support"],
                    "offset_bp": df["dist"] if kind == "call" else df["nearest"],
                    "_c1": df["chrom1"], "_p1": df["pos1"], "_c2": df["chrom2"], "_p2": df["pos2"],
                })
            table = pd.concat([rows(cm, "call"), rows(tm[tm["status"] == "missed"], "truth")],
                              ignore_index=True)
            show = st.multiselect("Show", ["matched", "not in truth", "missed"],
                                  default=["missed", "not in truth", "matched"], key="truth_show")
            order = {"missed": 0, "not in truth": 1, "matched": 2}
            table = (table[table["status"].isin(show)]
                     .sort_values(["status", "support"], key=lambda c: c.map(order) if c.name == "status"
                                  else -c.fillna(0))
                     .reset_index(drop=True))
            if genes_all is not None and 0 < len(table) <= 1500:
                table.insert(5, "genes_a", [T.genes_at(genes_all, c, p) for c, p in zip(table["_c1"], table["_p1"])])
                table.insert(7, "genes_b", [T.genes_at(genes_all, c, p) if isinstance(c, str) else ""
                                            for c, p in zip(table["_c2"], table["_p2"])])
            tsv_out = table[[c for c in table.columns if not c.startswith("_")]]
            # display copy: whole numbers with separators, blank instead of "None" for missing values
            visible = tsv_out.copy()
            for col in ("size", "support", "offset_bp"):
                visible[col] = [f"{v:,.0f}" if pd.notna(v) and np.isfinite(v) else "" for v in visible[col]]
            st.caption("offset_bp: distance to the matched junction, or for missed events to the nearest "
                       "call on the same chromosomes (just above the tolerance? raise it). "
                       "Click a row to zoom there.")
            sel = None
            try:
                ev = st.dataframe(visible, hide_index=True, on_select="rerun", selection_mode="single-row",
                                  key=f"truth_tbl_{ss['nav']}")
                sel = ev["selection"]["rows"] if ev else []
            except TypeError:                     # Streamlit < 1.35: no row selection
                st.dataframe(visible, hide_index=True)
                pick = st.selectbox("Zoom to", range(len(table)), index=None, key=f"truth_pick_{ss['nav']}",
                                    format_func=lambda i: f"{table.at[i, 'status']}: {table.at[i, 'end_a']} "
                                                          f"↔ {table.at[i, 'end_b']}")
                sel = [] if pick is None else [pick]
            if sel:
                r = table.iloc[sel[0]]
                c2 = r["_c2"] if isinstance(r["_c2"], str) else None
                navigate(T.junction_region(r["_c1"], r["_p1"], c2, r["_p2"], zoom_pad))
            st.download_button("Download comparison (TSV)", tsv_out.to_csv(sep="\t", index=False),
                               "truth_comparison.tsv")
