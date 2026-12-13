"""
tracks.py - parsing + geometry for a gTrack-style viewer of wf-human-variation outputs.

No pysam / plotly dependency: everything here is pandas + numpy, so it can be
tested anywhere. Large files are streamed in chunks and filtered to the requested
windows, so a whole-genome bedMethyl never has to fit in memory.

Inputs it understands (wf-human-variation naming):
    {alias}.wf_sv.vcf.gz            Sniffles2 SVs (DEL/DUP/INV/INS/BND)
    {alias}.wf_cnv.vcf.gz           Spectre CNV calls (DEL/DUP with END)
    {alias}.regions.bed.gz          mosdepth binned depth (chrom start end depth)
    {alias}.wf_mods[.1|.2].bedmethyl.gz   modkit bedMethyl (aggregate / HP1 / HP2)
    any 4-column BED/bedGraph       treated as CN segments (e.g. QDNAseq, your own caller)
"""
from __future__ import annotations

import gzip
import io
import re
from dataclasses import dataclass

import numpy as np
import pandas as pd


# ---------------------------------------------------------------------------
# Chromosome names & windows
# ---------------------------------------------------------------------------
def norm_chrom(c: str) -> str:
    """'chr8' and '8' compare equal; chrM/MT handled."""
    c = str(c)
    c = c[3:] if c.lower().startswith("chr") else c
    return "M" if c in ("MT", "M") else c


@dataclass
class Window:
    chrom: str          # as typed by the user
    start: int
    end: int
    offset: float = 0.0  # where this window starts on the concatenated x axis

    @property
    def key(self) -> str:
        return norm_chrom(self.chrom)

    @property
    def width(self) -> int:
        return self.end - self.start

    def label(self) -> str:
        return f"{self.chrom}:{self.start/1e6:.2f}-{self.end/1e6:.2f} Mb"


_REGION_RE = re.compile(r"^\s*([\w.]+)\s*:\s*([\d,._eE+]+)\s*-\s*([\d,._eE+]+)\s*$")


def _num(s: str) -> int:
    s = s.replace(",", "").replace("_", "")
    return int(float(s))


def parse_windows(text: str, gap_frac: float = 0.04) -> list[Window]:
    """
    'chr8:126e6-130e6, chr14:105e6-107e6'  ->  list of Windows laid out side by side
    (gTrack's multi-window view). A gap of gap_frac * total width separates windows.
    """
    wins = []
    for part in re.split(r"[;,\n]+(?=\s*[\w.]+\s*:)", text.strip()):
        if not part.strip():
            continue
        m = _REGION_RE.match(part)
        if not m:
            raise ValueError(f"Can't parse region '{part.strip()}'. Use chr:start-end.")
        chrom, s, e = m.group(1), _num(m.group(2)), _num(m.group(3))
        if e <= s:
            raise ValueError(f"End must be larger than start in '{part.strip()}'.")
        wins.append(Window(chrom, s, e))
    if not wins:
        raise ValueError("No region given.")
    total = sum(w.width for w in wins)
    gap = gap_frac * total
    off = 0.0
    for w in wins:
        w.offset = off
        off += w.width + gap
    return wins


def padded_regions(wins: list[Window], pad: int) -> str:
    """Region text with every window widened by `pad` bp on both sides."""
    return "\n".join(f"{w.chrom}:{max(0, w.start - pad)}-{w.end + pad}" for w in wins)


def to_global(wins: list[Window], chrom: str, pos) -> np.ndarray:
    """Genomic position(s) -> concatenated x coordinate. NaN if outside every window."""
    pos = np.asarray(pos, dtype=float)
    out = np.full(pos.shape, np.nan)
    k = norm_chrom(chrom)
    for w in wins:
        if w.key == k:
            inside = (pos >= w.start) & (pos <= w.end) & np.isnan(out)
            out[inside] = w.offset + (pos[inside] - w.start)
    return out


def overlaps_any(df: pd.DataFrame, wins: list[Window],
                 chrom_col="chrom", start_col="start", end_col="end") -> pd.Series:
    """Overlap (not containment!) so features spanning a window edge are kept."""
    keys = df[chrom_col].map(norm_chrom)
    mask = pd.Series(False, index=df.index)
    for w in wins:
        mask |= (keys == w.key) & (df[start_col] < w.end) & (df[end_col] > w.start)
    return mask


def axis_ticks(wins: list[Window], n_per_window: int = 4):
    """Tick positions / labels at 'nice' Mb values (1, 2, 5 x 10^k) inside each window."""
    vals, text = [], []
    total = sum(w.width for w in wins)
    for w in wins:
        n = max(2, round(n_per_window * len(wins) * w.width / total)) if len(wins) > 1 else n_per_window
        raw = w.width / n
        mag = 10 ** np.floor(np.log10(raw))
        step = next(m * mag for m in (1, 2, 5, 10) if m * mag >= raw)
        dec = max(0, int(-np.floor(np.log10(step / 1e6)))) if step < 1e6 else 0
        first = np.ceil(w.start / step) * step
        for t in np.arange(first, w.end + 1, step):
            vals.append(w.offset + t - w.start)
            text.append(f"{t/1e6:.{dec}f}")
    return vals, text


# ---------------------------------------------------------------------------
# Low-level file helpers
# ---------------------------------------------------------------------------
def _open_text(path: str):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":            # gzip or bgzip
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding="utf-8")
    return open(path, "r", encoding="utf-8")


def _try_tabix(path: str, wins: list[Window]):
    """If pysam is installed and a .tbi/.csi index exists, yield only the needed lines."""
    import os
    if not (os.path.exists(path + ".tbi") or os.path.exists(path + ".csi")):
        return None
    try:
        import pysam
    except ImportError:
        return None
    tbx = pysam.TabixFile(path)
    contigs = {norm_chrom(c): c for c in tbx.contigs}
    lines = []
    for w in wins:
        c = contigs.get(w.key)
        if c is None:
            continue
        lines.extend(tbx.fetch(c, max(0, w.start - 1), w.end))
    tbx.close()
    return lines


def read_bed_like(path: str, wins: list[Window], ncols: int | None = None,
                  chunksize: int = 2_000_000) -> pd.DataFrame:
    """
    Read a BED-like file keeping only rows that overlap the windows.
    Uses tabix when available, otherwise streams in chunks (low memory).
    Splits on any whitespace, which also handles modkit's older
    'tabs for the first 10 columns, spaces after' bedMethyl format.
    """
    lines = _try_tabix(path, wins)
    if lines is not None:
        src = io.StringIO("\n".join(lines))
    else:
        src = _open_text(path)

    keep = []
    reader = pd.read_csv(src, sep=r"\s+", header=None, comment="#",
                         chunksize=chunksize, low_memory=False,
                         usecols=range(ncols) if ncols else None)
    wanted = {w.key for w in wins}
    for chunk in reader:
        # skip "track"/"browser" header lines that slipped through
        chunk = chunk[~chunk[0].astype(str).str.startswith(("track", "browser"))]
        if chunk.empty:
            continue
        chunk = chunk[chunk[0].map(norm_chrom).isin(wanted)]
        if chunk.empty:
            continue
        chunk[1] = pd.to_numeric(chunk[1])
        chunk[2] = pd.to_numeric(chunk[2])
        m = overlaps_any(chunk, wins, 0, 1, 2)
        keep.append(chunk[m])
    if not keep:
        return pd.DataFrame()
    return pd.concat(keep, ignore_index=True)


# ---------------------------------------------------------------------------
# VCF parsing (SV and CNV) - plain text, no pysam needed
# ---------------------------------------------------------------------------
_BND_RE = re.compile(r"([\[\]])([^\[\]:]+):(\d+)([\[\]])")


def _parse_info(s: str) -> dict:
    d = {}
    if s in (".", ""):
        return d
    for kv in s.split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            d[k] = v
        else:
            d[kv] = True
    return d


def bnd_orientation(alt: str):
    """
    VCF 4.x breakend ALT -> (partner_chrom, partner_pos, side_at_pos, side_at_partner)
    'side' says which flank of the breakpoint stays attached to the junction:
        'L' = sequence to the left (<= pos) is kept, 'R' = sequence to the right.
        t[p[  -> POS L, partner R        t]p]  -> POS L, partner L
        ]p]t  -> POS R, partner L        [p[t  -> POS R, partner R
    """
    m = _BND_RE.search(alt)
    if not m:
        return None
    bracket, pchrom, ppos = m.group(1), m.group(2), int(m.group(3))
    pos_side = "R" if alt[0] in "[]" else "L"   # bases first -> left flank kept
    partner_side = "R" if bracket == "[" else "L"
    return pchrom, ppos, pos_side, partner_side


def parse_vcf_text(path: str) -> tuple[pd.DataFrame, list[str]]:
    """Return one row per record with parsed INFO/FORMAT (first sample) and the sample names."""
    rows, samples = [], []
    with _open_text(path) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                continue
            info = _parse_info(f[7])
            keys = f[8].split(":") if len(f) >= 10 else []
            per_sample = [dict(zip(keys, v.split(":"))) for v in f[9:]]
            fmt = per_sample[0] if per_sample else {}
            rows.append(dict(CHROM=f[0], POS=int(f[1]), ID=f[2], REF=f[3], ALT=f[4],
                             QUAL=f[5], FILTER=f[6], INFO=info, FMT=fmt, SAMPLES=per_sample))
    return pd.DataFrame(rows), samples


def _support(info: dict, samples: list[dict]) -> float:
    """
    Supporting reads: INFO SUPPORT (Sniffles2) / RE (Sniffles1), otherwise the largest
    FORMAT DV across samples (Severus somatic VCFs carry tumour and normal columns).
    NaN when the file has no read support at all (e.g. a truth set).
    """
    for k in ("SUPPORT", "RE"):
        try:
            return float(info[k])
        except (KeyError, TypeError, ValueError):
            pass
    for key in ("DV", "AD"):          # DV: Sniffles/Severus; AD: alt reads (single value or ref,alt,...)
        vals = []
        for smp in samples:
            v = smp.get(key, "")
            parts = [x for x in v.split(",") if x not in ("", ".")]
            try:
                nums = [float(x) for x in parts]
            except ValueError:
                continue
            if nums:
                vals.append(sum(nums[1:]) if len(nums) > 1 else nums[0])
        if vals:
            return max(vals)
    return np.nan


def parse_sv_vcf(path: str, pass_only: bool = True, min_support: int = 0) -> pd.DataFrame:
    """
    SV VCF -> junction table. Tested with Sniffles2 (wf-human-variation), the
    wf-somatic-variation SV VCF and breakend-style truth sets.
    Any record whose ALT uses breakend notation (N[chr:pos[ ...) is read as a breakend,
    whatever its SVTYPE (truth sets write DELs that way), and each breakend pair
    (two records, one per side) is drawn once.
    Each row: chrom1,pos1,side1, chrom2,pos2,side2, svtype, svlen, support, id
    (side = which flank the junction keeps; drives where arcs attach on CN segments)
    Insertions are kept with chrom2 = None (drawn as ticks, not arcs).
    """
    raw, _ = parse_vcf_text(path)
    if raw.empty:
        return pd.DataFrame(columns=["chrom1", "pos1", "side1", "chrom2", "pos2", "side2",
                                     "svtype", "svlen", "support", "id", "filter"])
    out, seen = [], set()
    for r in raw.itertuples(index=False):
        info = r.INFO
        if pass_only and r.FILTER not in ("PASS", "."):
            continue
        support = _support(info, r.SAMPLES)
        if not np.isnan(support) and support < min_support:   # unknown support (truth sets) is kept
            continue
        svtype = str(info.get("SVTYPE", "UNK")).upper()
        svlen = info.get("SVLEN", "")
        try:
            svlen = abs(int(float(svlen)))
        except (TypeError, ValueError):
            svlen = np.nan
        end = int(info.get("END", r.POS)) if str(info.get("END", "")).lstrip("-").isdigit() else r.POS
        rec = dict(chrom1=r.CHROM, pos1=r.POS, chrom2=None, pos2=np.nan, side1="L", side2="R",
                   svtype=svtype, svlen=svlen, support=support, id=r.ID, filter=r.FILTER)

        o = bnd_orientation(r.ALT)
        if o:                                          # breakend notation, any SVTYPE
            pchrom = "chr" + o[0][3:] if o[0].startswith("CHR") else o[0]   # 'CHR6' -> 'chr6'
            rec.update(chrom2=pchrom, pos2=o[1], side1=o[2], side2=o[3])
            a = (norm_chrom(r.CHROM), r.POS, o[2])
            b = (norm_chrom(pchrom), o[1], o[3])
            key = (a, b) if a <= b else (b, a)
            if key in seen:                            # the mate record of a pair already drawn
                continue
            seen.add(key)
        elif svtype == "BND":
            if "CHR2" in info:                         # older Sniffles style
                rec.update(chrom2=info["CHR2"], pos2=end)
            else:
                continue
        elif svtype == "DEL":
            rec.update(chrom2=r.CHROM, pos2=end, side1="L", side2="R")
        elif svtype == "DUP":
            rec.update(chrom2=r.CHROM, pos2=end, side1="R", side2="L")
        elif svtype == "INV":
            # Sniffles2 reports INV as one record; draw as two junctions (+/+ and -/-)
            rec.update(chrom2=r.CHROM, pos2=end, side1="L", side2="L")
            out.append(rec.copy())
            rec.update(side1="R", side2="R")
        elif svtype == "INS":
            rec.update(chrom2=None, pos2=np.nan)
        else:
            if end != r.POS:
                rec.update(chrom2=r.CHROM, pos2=end)
        out.append(rec)
    return pd.DataFrame(out)


def parse_cnv_vcf(path: str) -> pd.DataFrame:
    """
    Spectre CNV VCF (wf_cnv.vcf.gz) -> segments chrom,start,end,cn.
    Uses a CN value if present in FORMAT or INFO (cn_source='caller'); otherwise a
    placeholder DEL->1 (0 if hom-alt), DUP->3 (cn_source='guess') that
    refine_cn_from_depth() can replace with the coverage-derived copy number.
    """
    raw, _ = parse_vcf_text(path)
    segs = []
    for r in raw.itertuples(index=False):
        info, fmt = r.INFO, r.FMT
        if "END" not in info:
            continue
        svtype = str(info.get("SVTYPE", r.ALT.strip("<>"))).upper()
        cn = fmt.get("CN", info.get("CN"))
        source = "caller"
        try:
            cn = float(cn)
        except (TypeError, ValueError):
            source = "guess"
            gt = fmt.get("GT", "")
            if svtype == "DEL":
                cn = 0.0 if gt in ("1/1", "1|1") else 1.0
            elif svtype == "DUP":
                cn = 4.0 if gt in ("1/1", "1|1") else 3.0
            else:
                continue
        segs.append(dict(chrom=r.CHROM, start=r.POS, end=int(info["END"]), cn=cn,
                         svtype=svtype, id=r.ID, cn_source=source))
    return pd.DataFrame(segs)


def read_cn_segments(path: str, wins: list[Window]) -> pd.DataFrame:
    """CN segments from either a Spectre VCF or a 4-column BED (chrom start end cn)."""
    name = path.lower()
    if ".vcf" in name:
        df = parse_cnv_vcf(path)
        if df.empty:
            return df
        return df[overlaps_any(df, wins)].reset_index(drop=True)
    df = read_bed_like(path, wins, ncols=4)
    if df.empty:
        return df
    df.columns = ["chrom", "start", "end", "cn"]
    df["cn"] = pd.to_numeric(df["cn"], errors="coerce")
    return df.dropna(subset=["cn"]).assign(cn_source="caller")


def refine_cn_from_depth(segs: pd.DataFrame, depth: pd.DataFrame, min_bins: int = 5) -> pd.DataFrame:
    """
    Replace placeholder CNs (cn_source == 'guess') with the rounded median of the
    coverage-derived CN (depth['cn_est']) inside the segment. A DUP called by the
    caller without a CN value then shows its real level (e.g. 8) instead of 3.
    """
    if segs.empty or depth is None or depth.empty or "cn_source" not in segs:
        return segs
    segs = segs.copy()
    dk = depth["chrom"].map(norm_chrom)
    for i, r in segs[segs["cn_source"] == "guess"].iterrows():
        m = (dk == norm_chrom(r["chrom"])) & (depth["start"] >= r["start"]) & (depth["end"] <= r["end"])
        if m.sum() >= min_bins:
            segs.at[i, "cn"] = float(max(0, round(depth.loc[m, "cn_est"].median())))
            segs.at[i, "cn_source"] = "depth"
    return segs


def fill_baseline(segs: pd.DataFrame, wins: list[Window], ploidy: float = 2.0) -> pd.DataFrame:
    """
    CNV callers only report altered regions. Fill the gaps of each window with the
    baseline ploidy so we get a continuous piecewise-constant CN profile (gTrack style).
    """
    out = []
    for w in wins:
        s = segs[segs["chrom"].map(norm_chrom) == w.key] if not segs.empty else segs
        s = s.sort_values("start") if not s.empty else s
        cur = w.start
        if not s.empty:
            for r in s.itertuples(index=False):
                a, b = max(r.start, w.start), min(r.end, w.end)
                if b <= a:
                    continue
                if a > cur:
                    out.append(dict(chrom=w.chrom, start=cur, end=a, cn=ploidy, called=False,
                                    cn_source="baseline"))
                out.append(dict(chrom=w.chrom, start=a, end=b, cn=r.cn, called=True,
                                cn_source=getattr(r, "cn_source", "caller")))
                cur = max(cur, b)
        if cur < w.end:
            out.append(dict(chrom=w.chrom, start=cur, end=w.end, cn=ploidy, called=False,
                            cn_source="baseline"))
    return pd.DataFrame(out)


# ---------------------------------------------------------------------------
# Depth (mosdepth) -> binned copy-number estimate
# ---------------------------------------------------------------------------
def read_depth(path: str, wins: list[Window]) -> pd.DataFrame:
    df = read_bed_like(path, wins, ncols=4)
    if df.empty:
        return df
    df.columns = ["chrom", "start", "end", "depth"]
    df["depth"] = pd.to_numeric(df["depth"], errors="coerce")
    return df.dropna()


def genome_median_depth(path: str, chunksize: int = 2_000_000) -> float:
    """
    Approximate genome-wide median depth (streamed histogram, autosomes only, low memory).
    Used as the baseline-ploidy depth: the median of the current view is wrong when the
    view is mostly amplified or deleted.
    """
    edges = np.arange(0, 2001, 0.25)
    hist = np.zeros(len(edges) - 1)
    reader = pd.read_csv(_open_text(path), sep=r"\s+", header=None, comment="#",
                         usecols=[0, 3], chunksize=chunksize)
    for ch in reader:
        k = ch[0].map(norm_chrom)
        d = pd.to_numeric(ch.loc[k.str.fullmatch(r"\d+"), 3], errors="coerce").dropna()
        if d.empty:
            continue
        hist += np.histogram(d.to_numpy(), bins=edges)[0]
    if hist.sum() == 0:
        return float("nan")
    c = np.cumsum(hist)
    return float(edges[np.searchsorted(c, c[-1] / 2)])


def tumour_normal_cn(tumour: pd.DataFrame, normal: pd.DataFrame, med_t: float, med_n: float,
                     ploidy: float) -> pd.DataFrame:
    """
    CN estimate from the tumour/normal depth ratio of matching mosdepth bins. Dividing by the
    normal cancels GC, mappability and bin-specific coverage biases that a tumour-only
    estimate keeps.
    """
    m = tumour.merge(normal[["chrom", "start", "end", "depth"]], on=["chrom", "start", "end"],
                     suffixes=("", "_normal"))
    ok = m["depth_normal"] > 0
    m = m[ok].copy()
    m["cn_est"] = ploidy * (m["depth"] / med_t) / (m["depth_normal"] / med_n)
    return m


def cn_axis_top(cn_segs: pd.DataFrame, cov_pts: pd.DataFrame, ploidy: float) -> float:
    """
    Highest CN the y-axis must show: the largest segment CN and the 99.5th percentile of
    the coverage points (NaN-safe: rebin() inserts NaN rows to break lines between windows).
    """
    vals = [ploidy + 1]
    if cn_segs is not None and not cn_segs.empty:
        vals.append(float(np.nanmax(cn_segs["cn"])))
    if cov_pts is not None and not cov_pts.empty and cov_pts["cn_est"].notna().any():
        vals.append(float(np.nanpercentile(cov_pts["cn_est"], 99.5)))
    return max(v for v in vals if np.isfinite(v))


def _insert_rows(part: pd.DataFrame, filler: pd.DataFrame, after: np.ndarray) -> pd.DataFrame:
    """Insert filler row k after row after[k] of part."""
    key = np.concatenate([np.arange(len(part)), np.asarray(after) + 0.5])
    both = pd.concat([part, filler], ignore_index=True)
    return both.iloc[np.argsort(key, kind="stable")].reset_index(drop=True)


def rebin(df: pd.DataFrame, wins: list[Window], value_col: str, n_bins: int = 600,
          weight_col: str | None = None, break_gap: float | None = None) -> pd.DataFrame:
    """
    Aggregate fine bins/CpGs into ~n_bins points across the view (weighted mean).
    break_gap: when set, a NaN row is inserted wherever two neighbouring points are further apart
    than break_gap bin widths, so lines don't cross stretches without data (e.g. unphased regions).
    """
    if df.empty:
        return pd.DataFrame(columns=["chrom", "pos", "x", value_col, "n"])
    total = sum(w.width for w in wins)
    res = []
    for w in wins:
        d = df[df["chrom"].map(norm_chrom) == w.key]
        if d.empty:
            continue
        nb = max(10, int(n_bins * w.width / total))
        edges = np.linspace(w.start, w.end, nb + 1)
        mid = (d["start"].to_numpy() + d["end"].to_numpy()) / 2
        idx = np.clip(np.searchsorted(edges, mid, side="right") - 1, 0, nb - 1)
        wts = d[weight_col].to_numpy(dtype=float) if weight_col else np.ones(len(d))
        vals = d[value_col].to_numpy(dtype=float)
        sw = np.bincount(idx, weights=wts, minlength=nb)
        sv = np.bincount(idx, weights=wts * vals, minlength=nb)
        cnt = np.bincount(idx, minlength=nb)
        ok = sw > 0
        pos = ((edges[:-1] + edges[1:]) / 2)[ok]
        part = pd.DataFrame({"chrom": w.chrom, "pos": pos,
                             "x": w.offset + pos - w.start,
                             value_col: sv[ok] / sw[ok], "n": cnt[ok]})
        if break_gap and len(part) > 1:
            wide = np.nonzero(np.diff(part["pos"].to_numpy()) > break_gap * (w.width / nb))[0]
            if wide.size:                         # NaN row between the two points around each gap
                filler = pd.DataFrame({"chrom": w.chrom, "pos": np.nan,
                                       "x": (part["x"].to_numpy()[wide] + part["x"].to_numpy()[wide + 1]) / 2,
                                       value_col: np.nan, "n": 0})
                part = _insert_rows(part, filler, wide)
        res.append(part)
        # NaN row = line break, so traces don't join across the gap between windows
        res.append(pd.DataFrame({"chrom": [w.chrom], "pos": [np.nan], "x": [w.offset + w.width],
                                 value_col: [np.nan], "n": [0]}))
    return pd.concat(res, ignore_index=True) if res else pd.DataFrame()


# ---------------------------------------------------------------------------
# Methylation (modkit bedMethyl)
# ---------------------------------------------------------------------------
def read_bedmethyl(path: str, wins: list[Window], mod_code: str = "m",
                   min_cov: int = 5) -> pd.DataFrame:
    """
    modkit bedMethyl columns (0-based):
      0 chrom 1 start 2 end 3 mod_code 4 score 5 strand 6-8 thick/colour
      9 Nvalid_cov  10 percent_modified  11 Nmod ...
    NB: column 4 ('score') is NOT methylation; percent modified is column 10.
    """
    df = read_bed_like(path, wins, ncols=12)
    if df.empty:
        return df
    df = df[[0, 1, 2, 3, 5, 9, 10]]
    df.columns = ["chrom", "start", "end", "mod", "strand", "valid_cov", "pct"]
    df = df[df["mod"].astype(str) == mod_code]
    df["valid_cov"] = pd.to_numeric(df["valid_cov"], errors="coerce")
    df["pct"] = pd.to_numeric(df["pct"], errors="coerce")
    return df[df["valid_cov"] >= min_cov].dropna()


# ---------------------------------------------------------------------------
# Junction geometry (the gTrack look)
# ---------------------------------------------------------------------------
def cn_at(cn_segs: pd.DataFrame, chrom: str, pos: float, side: str, default: float) -> float:
    """CN of the flank the junction attaches to ('L' = just left of pos, 'R' = just right)."""
    if cn_segs is None or cn_segs.empty:
        return default
    probe = pos - 1 if side == "L" else pos + 1
    k = norm_chrom(chrom)
    hit = cn_segs[(cn_segs["chrom"].map(norm_chrom) == k) &
                  (cn_segs["start"] <= probe) & (cn_segs["end"] > probe)]
    return float(hit["cn"].iloc[0]) if not hit.empty else default


def junction_region(c1, p1, c2, p2, pad: int, merge_within: float = 3e6) -> str:
    """Region text that frames both ends of a junction: one window if close, else two."""
    if c2 is None or (isinstance(c2, float) and np.isnan(c2)):
        return f"{c1}:{max(0, int(p1 - pad)):,}-{int(p1 + pad):,}"
    if norm_chrom(c1) == norm_chrom(c2) and abs(p2 - p1) < merge_within:
        a, b = sorted((p1, p2))
        return f"{c1}:{max(0, int(a - pad)):,}-{int(b + pad):,}"
    return (f"{c1}:{max(0, int(p1 - pad)):,}-{int(p1 + pad):,}\n"
            f"{c2}:{max(0, int(p2 - pad)):,}-{int(p2 + pad):,}")


def zoom_windows(wins: list[Window], factor: float) -> str:
    """Zoom every window around its centre (factor > 1 = zoom out)."""
    out = []
    for w in wins:
        c, half = (w.start + w.end) / 2, w.width * factor / 2
        out.append(f"{w.chrom}:{max(0, int(c - half)):,}-{int(c + half):,}")
    return "\n".join(out)


class CoverageCN:
    """
    Flank-side CN from binned coverage, for when there are no CN segments to attach arcs to.
    Median of the k (default 5) bins just left ('L') or just right ('R') of a breakpoint, so a deletion
    on a gained arm starts at the arm's level instead of the genome baseline.
    """
    def __init__(self, cov: pd.DataFrame, k: int = 5, max_gap: float = 2e6):
        self.k, self.max_gap, self.by = k, max_gap, {}
        if cov is None or cov.empty:
            return
        c = cov.dropna(subset=["cn_est"])
        for key, d in c.groupby(c["chrom"].map(norm_chrom)):
            d = d.sort_values("start")
            self.by[key] = (d["start"].to_numpy(), d["end"].to_numpy(), d["cn_est"].to_numpy())

    def __call__(self, chrom, pos, side, default):
        t = self.by.get(norm_chrom(chrom))
        if t is None:
            return default
        st_, en, cn = t
        if side == "L":
            i = np.searchsorted(en, pos, side="right")     # bins ending at or before pos
            sel = slice(max(0, i - self.k), i)
            if i == 0 or pos - en[i - 1] > self.max_gap:
                return default
        else:
            i = np.searchsorted(st_, pos, side="left")     # bins starting at or after pos
            sel = slice(i, i + self.k)
            if i >= len(st_) or st_[i] - pos > self.max_gap:
                return default
        v = cn[sel]
        return float(np.median(v)) if v.size else default


def bezier(x0, y0, x1, y1, h, n=40):
    """Quadratic Bezier arc from (x0,y0) to (x1,y1) peaking ~h above the higher end."""
    t = np.linspace(0, 1, n)
    cx, cy = (x0 + x1) / 2, max(y0, y1) + 2 * h   # control point (curve peak = h)
    xs = (1 - t) ** 2 * x0 + 2 * (1 - t) * t * cx + t ** 2 * x1
    ys = (1 - t) ** 2 * y0 + 2 * (1 - t) * t * cy + t ** 2 * y1
    return xs, ys


def junction_geometry(sv: pd.DataFrame, wins: list[Window], cn_segs: pd.DataFrame | None,
                      y_default: float, arc_scale: float, min_arc_frac: float = 0.006,
                      cov: pd.DataFrame | None = None) -> dict:
    """
    Turn junctions into drawable pieces:
      arcs    - both ends visible: Bezier between the two attached CN levels
      stubs   - one end visible: short vertical line + label pointing to the partner
      ins     - insertions: ticks at their position
    Arc height grows with the span so nested events stay readable.
    """
    total = sum(w.width for w in wins) * (1 + 0.04 * (len(wins) - 1))
    arcs, stubs, ins = [], [], []
    if sv is None or sv.empty:
        return dict(arcs=arcs, stubs=stubs, ins=ins)

    # where arc ends attach: CN segments if we have them, else flank coverage, else baseline
    if cn_segs is not None and not cn_segs.empty:
        def y_at(c, p, side, d):
            return cn_at(cn_segs, c, p, side, d)
    elif cov is not None and not cov.empty:
        y_at = CoverageCN(cov)
    else:
        def y_at(c, p, side, d):
            return d

    for r in sv.itertuples(index=False):
        x1 = to_global(wins, r.chrom1, [r.pos1])[0]
        if r.chrom2 is None or (isinstance(r.chrom2, float) and np.isnan(r.chrom2)):
            if not np.isnan(x1):
                y = y_at(r.chrom1, r.pos1, "L", y_default)
                ins.append(dict(x=x1, y=y, svtype=r.svtype, id=r.id, chrom=r.chrom1,
                                pos=r.pos1, svlen=r.svlen, support=r.support))
            continue
        x2 = to_global(wins, r.chrom2, [r.pos2])[0]
        y1 = y_at(r.chrom1, r.pos1, r.side1, y_default)
        y2 = y_at(r.chrom2, r.pos2, r.side2, y_default)
        base = dict(svtype=r.svtype, id=r.id, support=r.support, svlen=r.svlen,
                    c1=r.chrom1, p1=int(r.pos1), c2=r.chrom2, p2=int(r.pos2),
                    a=f"{r.chrom1}:{int(r.pos1):,} ({r.side1})",
                    b=f"{r.chrom2}:{int(r.pos2):,} ({r.side2})")
        if not np.isnan(x1) and not np.isnan(x2):
            span = abs(x2 - x1) / total
            h = arc_scale * (0.25 + 0.75 * np.sqrt(span))
            # short events (a 50 kb DEL on a whole chromosome) would be a 1-pixel spike:
            # widen the foot to min_arc_frac of the view, centred on the true midpoint.
            # Hover / table still report the true breakpoints.
            min_w = min_arc_frac * total
            true_x = (x1, x2)
            if abs(x2 - x1) < min_w:
                m, sgn = (x1 + x2) / 2, (1 if x2 >= x1 else -1)
                x1, x2 = m - sgn * min_w / 2, m + sgn * min_w / 2
            xs, ys = bezier(x1, y1, x2, y2, h)
            arcs.append(dict(xs=xs, ys=ys, xm=xs[len(xs) // 2], ym=ys[len(ys) // 2],
                             true_x=true_x, **base))
        elif not np.isnan(x1) or not np.isnan(x2):
            x, y = (x1, y1) if not np.isnan(x1) else (x2, y2)
            other = base["b"] if not np.isnan(x1) else base["a"]
            stubs.append(dict(x=x, y0=y, partner=other, **base))

    # stagger nearby stubs in up to 3 tiers so their labels don't pile up
    stubs.sort(key=lambda s: s["x"])
    last_x = [-np.inf] * 3
    for s in stubs:
        tier = next((i for i in range(3) if s["x"] - last_x[i] > 0.06 * total), 0)
        last_x[tier] = s["x"]
        s["y1"] = s["y0"] + arc_scale * (0.6 + 0.5 * tier)
    return dict(arcs=arcs, stubs=stubs, ins=ins)


# ---------------------------------------------------------------------------
# Gene annotation (GTF, e.g. GENCODE basic, or BED12)
# ---------------------------------------------------------------------------
_ATTR = {k: rf'{k} "([^"]+)"' for k in
         ("gene_id", "gene_name", "gene_type", "gene_biotype", "transcript_id")}


def read_genes(path: str, chunksize: int = 500_000):
    """
    Whole-genome gene models, reduced to ONE transcript per gene:
      Ensembl_canonical tag > MANE_Select tag > longest transcript.
    Returns (genes, exons):
      genes: gene_id, name, type, chrom, start, end, strand, tx_id   (0-based half-open)
      exons: tx_id, start, end
    Parse once and cache: a GENCODE GTF reduces to ~60k genes, a few MB in memory.
    """
    low = path.lower()
    if low.endswith((".bed", ".bed.gz", ".bed12", ".bed12.gz")):
        return _read_bed12(path)

    tx_rows, ex_rows = [], []
    reader = pd.read_csv(_open_text(path), sep="\t", header=None, comment="#",
                         usecols=[0, 2, 3, 4, 6, 8], chunksize=chunksize,
                         names=["chrom", "src", "feature", "start", "end", "score",
                                "strand", "frame", "attr"], dtype=str)
    for ch in reader:
        ch = ch[ch["feature"].isin(["transcript", "exon"])]
        if ch.empty:
            continue
        ch = ch.assign(start=ch["start"].astype(int) - 1, end=ch["end"].astype(int))
        tid = ch["attr"].str.extract(_ATTR["transcript_id"], expand=False)
        t = ch[ch["feature"] == "transcript"]
        if not t.empty:
            a = t["attr"]
            gtype = a.str.extract(_ATTR["gene_type"], expand=False)
            gtype = gtype.fillna(a.str.extract(_ATTR["gene_biotype"], expand=False))
            name = a.str.extract(_ATTR["gene_name"], expand=False)
            gid = a.str.extract(_ATTR["gene_id"], expand=False)
            tx_rows.append(pd.DataFrame({
                "gene_id": gid, "name": name.fillna(gid), "type": gtype.fillna("unknown"),
                "chrom": t["chrom"], "start": t["start"], "end": t["end"],
                "strand": t["strand"], "tx_id": tid[t.index],
                "rank": np.where(a.str.contains('tag "Ensembl_canonical"', regex=False), 0,
                                 np.where(a.str.contains('tag "MANE_Select"', regex=False), 1, 2)),
            }))
        e = ch[ch["feature"] == "exon"]
        if not e.empty:
            ex_rows.append(pd.DataFrame({"tx_id": tid[e.index], "start": e["start"], "end": e["end"],
                                         "chrom": e["chrom"], "attr": e["attr"]}))
    if not tx_rows:
        raise ValueError("No 'transcript' rows found - is this a GTF (not GFF3)?")
    tx = pd.concat(tx_rows, ignore_index=True)
    tx["len"] = tx["end"] - tx["start"]
    best = (tx.sort_values(["gene_id", "rank", "len"], ascending=[True, True, False])
              .drop_duplicates("gene_id"))
    genes = best.drop(columns=["rank", "len"]).reset_index(drop=True)
    exons = pd.concat(ex_rows, ignore_index=True)
    exons = exons[exons["tx_id"].isin(set(genes["tx_id"]))][["tx_id", "start", "end"]]
    return genes, exons.reset_index(drop=True)


def _read_bed12(path):
    df = pd.read_csv(_open_text(path), sep="\t", header=None, comment="#")
    df = df[~df[0].astype(str).str.startswith(("track", "browser"))]
    genes, exons = [], []
    for i, r in enumerate(df.itertuples(index=False)):
        chrom, s, e, name = r[0], int(r[1]), int(r[2]), str(r[3]) if len(r) > 3 else f"g{i}"
        strand = r[5] if len(r) > 5 else "."
        tx = f"{name}#{i}"
        genes.append(dict(gene_id=tx, name=name, type="unknown", chrom=chrom, start=s, end=e,
                          strand=strand, tx_id=tx))
        if len(r) >= 12:
            sizes = [int(x) for x in str(r[10]).strip(",").split(",")]
            starts = [int(x) for x in str(r[11]).strip(",").split(",")]
            exons += [dict(tx_id=tx, start=s + a, end=s + a + b) for a, b in zip(starts, sizes)]
        else:
            exons.append(dict(tx_id=tx, start=s, end=e))
    return pd.DataFrame(genes), pd.DataFrame(exons)


def genes_at(genes: pd.DataFrame, chrom: str, pos: float) -> str:
    """Names of genes whose transcript span contains pos (for the junction table)."""
    if genes is None or genes.empty:
        return ""
    k = norm_chrom(chrom)
    hit = genes[(genes["key"] == k) & (genes["start"] <= pos) & (genes["end"] > pos)]
    return ",".join(hit["name"].astype(str))


def breakpoint_hits(genes: pd.DataFrame, breakpoints) -> pd.Series:
    """True for genes whose span contains any breakpoint."""
    hit = pd.Series(False, index=genes.index)
    by = {}
    for c, p in breakpoints:
        by.setdefault(norm_chrom(c), []).append(p)
    for k, ps in by.items():
        sub = genes["key"] == k
        if not sub.any():
            continue
        s = genes.loc[sub, "start"].to_numpy()[:, None]
        e = genes.loc[sub, "end"].to_numpy()[:, None]
        p = np.asarray(ps, dtype=float)[None, :]
        hit.loc[sub] = ((s <= p) & (e > p)).any(axis=1)
    return hit


def prepare_genes(genes: pd.DataFrame) -> pd.DataFrame:
    return genes.assign(key=genes["chrom"].map(norm_chrom))


def gene_layout(genes: pd.DataFrame, exons: pd.DataFrame, wins: list[Window],
                breakpoints: list[tuple[str, float]], highlight: set[str],
                label_limit: int = 60, max_rows: int = 6, plot_px: int = 1200,
                dense_threshold: int = 300, density_bins: int = 300) -> dict:
    """
    Pack genes into rows (gTrack/IGV 'expanded' style) so bodies + labels don't overlap.
    Genes containing a breakpoint, or listed in `highlight`, are flagged and always labelled.
    Dense mode: with more than `dense_threshold` genes in view (whole chromosomes), only the
    flagged genes are drawn, plus a gene-density strip (genes per bin) for the rest.
    Returns segments (None-separated) for introns/exons per group, label positions, n_rows,
    and density = (bin centres, counts, bin width) or None.
    """
    empty = dict(intron={"normal": ([], []), "hit": ([], [])},
                 exon={"normal": ([], []), "hit": ([], [])}, labels=[], n_rows=1, n_genes=0,
                 dense=False, density=None)
    if genes is None or genes.empty:
        return empty
    g = genes[overlaps_any(genes, wins)].copy()
    if g.empty:
        return empty
    total = wins[-1].offset + wins[-1].width
    per_char = total / plot_px * 7.0           # data units per label character

    bp = {}
    for c, p in breakpoints:
        bp.setdefault(norm_chrom(c), []).append(p)

    pieces = []   # one per (gene, window) after clipping
    for r in g.itertuples(index=False):
        hits = np.asarray(bp.get(r.key, []), dtype=float)
        is_hit = bool(((hits >= r.start) & (hits < r.end)).any()) if hits.size else False
        flag = is_hit or r.name.upper() in highlight
        for w in wins:
            if w.key != r.key or r.end <= w.start or r.start >= w.end:
                continue
            a, b = max(r.start, w.start), min(r.end, w.end)
            pieces.append(dict(name=r.name, tx=r.tx_id, strand=r.strand, type=r.type,
                               x0=w.offset + a - w.start, x1=w.offset + b - w.start,
                               w=w, gs=r.start, ge=r.end, chrom=r.chrom, hit=flag, bp=is_hit))
    n_genes = len({p["name"] for p in pieces})
    density = None
    dense = n_genes > dense_threshold
    if dense:
        mids = np.array([(p["x0"] + p["x1"]) / 2 for p in pieces])
        edges = np.linspace(0, total, density_bins + 1)
        counts = np.histogram(mids, bins=edges)[0]
        density = ((edges[:-1] + edges[1:]) / 2, counts, edges[1] - edges[0])
        pieces = [p for p in pieces if p["hit"]]
    show_all_labels = len({p["name"] for p in pieces}) <= label_limit
    pieces.sort(key=lambda p: (not p["hit"], p["x0"]))   # flagged genes get the top rows first

    row_end = []
    for p in pieces:
        p["label"] = show_all_labels or p["hit"]
        txt = f"{p['name']} {'→' if p['strand'] == '+' else '←' if p['strand'] == '-' else ''}"
        p["text"] = txt
        right = max(p["x1"], p["x0"] + (len(txt) * per_char if p["label"] else 0))
        pad = total * 0.004
        for i, e in enumerate(row_end):
            if p["x0"] > e + pad:
                p["row"] = i
                row_end[i] = right
                break
        else:
            if len(row_end) < max_rows:
                p["row"] = len(row_end)
                row_end.append(right)
            else:                                   # out of rows: overlap on the last row,
                p["row"] = max_rows - 1             # and drop the label unless it's flagged
                p["label"] = p["hit"]
                row_end[-1] = max(row_end[-1], p["x1"])

    txs = {p["tx"] for p in pieces}
    ex_sub = exons[exons["tx_id"].isin(txs)] if not exons.empty else exons
    ex_by_tx = {k: v for k, v in ex_sub.groupby("tx_id")} if not ex_sub.empty else {}
    out = dict(intron={"normal": ([], []), "hit": ([], [])},
               exon={"normal": ([], []), "hit": ([], [])}, labels=[], n_rows=max(1, len(row_end)),
               n_genes=n_genes, dense=dense, density=density)
    for p in pieces:
        grp = "hit" if p["bp"] else "normal"      # red = contains a breakpoint
        y = -p["row"]
        xs, ys = out["intron"][grp]
        xs += [p["x0"], p["x1"], None]
        ys += [y, y, None]
        ex = ex_by_tx.get(p["tx"])
        exs, eys = out["exon"][grp]
        w = p["w"]
        if ex is not None:
            for e in ex.itertuples(index=False):
                a, b = max(e.start, w.start), min(e.end, w.end)
                if b <= a:
                    continue
                x0, x1 = w.offset + a - w.start, w.offset + b - w.start
                if x1 - x0 < total * 0.0006:        # keep tiny exons visible
                    m = (x0 + x1) / 2
                    x0, x1 = m - total * 0.0003, m + total * 0.0003
                exs += [x0, x1, None]
                eys += [y, y, None]
        if p["label"]:
            out["labels"].append(dict(x=p["x0"], y=y + 0.38, text=p["text"], hit=p["hit"],
                                      bp=p["bp"], name=p["name"], type=p["type"],
                                      loc=f"{p['chrom']}:{p['gs']+1:,}-{p['ge']:,}",
                                      zoom=f"{p['chrom']}:{max(0, int(p['gs'] - 0.5 * (p['ge'] - p['gs']) - 5000)):,}-"
                                           f"{int(p['ge'] + 0.5 * (p['ge'] - p['gs']) + 5000):,}"))
    return out



# ---------------------------------------------------------------------------
# Cytobands (UCSC cytoBand.txt.gz): centromeres + heterochromatin shading
# ---------------------------------------------------------------------------
def read_cytobands(path: str) -> pd.DataFrame:
    """UCSC cytoBand file: chrom start end band gieStain."""
    df = pd.read_csv(_open_text(path), sep="\t", header=None, comment="#",
                     names=["chrom", "start", "end", "band", "stain"])
    return df.assign(key=df["chrom"].map(norm_chrom))


def cyto_shading(cyto: pd.DataFrame, wins: list[Window],
                 stains=("acen", "gvar", "stalk")) -> list[dict]:
    """Shaded spans (in concatenated x) for centromeres (acen) and heterochromatin (gvar, stalk)."""
    out = []
    if cyto is None or cyto.empty:
        return out
    c = cyto[cyto["stain"].isin(stains)]
    for w in wins:
        sub = c[(c["key"] == w.key) & (c["end"] > w.start) & (c["start"] < w.end)]
        for r in sub.itertuples(index=False):
            a, b = max(r.start, w.start), min(r.end, w.end)
            out.append(dict(x0=w.offset + a - w.start, x1=w.offset + b - w.start,
                            stain=r.stain, band=f"{r.chrom}{r.band}"))
    # merge touching spans of the same kind (the two acen bands p11.1 / q11.1)
    out.sort(key=lambda d: (d["stain"] == "acen", d["x0"]))
    merged = []
    for d in out:
        if merged and merged[-1]["stain"] == d["stain"] and d["x0"] <= merged[-1]["x1"] + 1:
            merged[-1]["x1"] = max(merged[-1]["x1"], d["x1"])
        else:
            merged.append(dict(d))
    return merged


# ---------------------------------------------------------------------------
# Call set vs truth set
# ---------------------------------------------------------------------------
def _ends(sv: pd.DataFrame) -> pd.DataFrame:
    """Order each junction's two ends (chromosome, position) so A <= B; INS keep only end A."""
    k1 = sv["chrom1"].map(norm_chrom)
    is_pt = sv["chrom2"].isna()
    k2 = sv["chrom2"].map(lambda c: norm_chrom(c) if isinstance(c, str) else "")
    p1, p2 = sv["pos1"].astype(float), sv["pos2"].astype(float)
    swap = (~is_pt) & ((k2 < k1) | ((k2 == k1) & (p2 < p1)))
    out = pd.DataFrame({"ka": k1.where(~swap, k2), "pa": p1.where(~swap, p2),
                        "kb": k2.where(~swap, k1), "pb": p2.where(~swap, p1), "point": is_pt},
                       index=sv.index)
    return out


def sv_span(sv: pd.DataFrame) -> pd.Series:
    """Event size: |pos2 - pos1| on one chromosome, SVLEN for insertions, inf between chromosomes."""
    same = sv["chrom2"].notna() & (sv["chrom1"].map(norm_chrom)
                                   == sv["chrom2"].map(lambda c: norm_chrom(c) if isinstance(c, str) else None))
    span = pd.Series(np.inf, index=sv.index)
    span[same] = (sv.loc[same, "pos2"].astype(float) - sv.loc[same, "pos1"].astype(float)).abs()
    pt = sv["chrom2"].isna()
    span[pt] = sv.loc[pt, "svlen"].astype(float)
    return span


def compare_sv(calls: pd.DataFrame, truth: pd.DataFrame, tol: int = 1000, near_max: float = 1e6):
    """
    Match calls to a truth set, one to one.
    A call matches a truth junction when both ends lie on the same chromosomes and each end is
    within `tol` bp (end order and SV type are ignored, since callers label the same junction
    differently: DEL vs BND, which record comes first). Insertions match insertions by position.
    Closest pairs are matched first.
    Returns (calls, truth, summary):
      calls  + status ('matched' / 'not in truth'), truth_id, dist
      truth  + status ('matched' / 'missed'), call_id, dist, nearest (bp to the closest call on
               the same chromosome pair, if within near_max; tells you if tol is too tight)
    """
    calls = calls.reset_index(drop=True).copy()
    truth = truth.reset_index(drop=True).copy()
    calls["status"], calls["truth_id"], calls["dist"] = "not in truth", "", np.nan
    truth["status"], truth["call_id"], truth["dist"], truth["nearest"] = "missed", "", np.nan, np.nan
    if not calls.empty and not truth.empty:
        ec, et = _ends(calls), _ends(truth)
        pairs = []                                    # (dist, call_i, truth_j)
        for (ka, kb, pt), t in et.groupby(["ka", "kb", "point"]):
            c = ec[(ec["ka"] == ka) & (ec["kb"] == kb) & (ec["point"] == pt)]
            if c.empty:
                continue
            d = np.abs(c["pa"].to_numpy()[:, None] - t["pa"].to_numpy()[None, :])
            if not pt:
                d = np.maximum(d, np.abs(c["pb"].to_numpy()[:, None] - t["pb"].to_numpy()[None, :]))
            near = d.min(axis=0)
            truth.loc[t.index, "nearest"] = np.where(near <= near_max, near, np.nan)
            ci, tj = np.nonzero(d <= tol)
            pairs += zip(d[ci, tj], c.index[ci], t.index[tj])
        used_c, used_t = set(), set()
        for dist, i, j in sorted(pairs):
            if i in used_c or j in used_t:
                continue
            used_c.add(i)
            used_t.add(j)
            calls.loc[i, ["status", "truth_id", "dist"]] = ["matched", truth.at[j, "id"], dist]
            truth.loc[j, ["status", "call_id", "dist"]] = ["matched", calls.at[i, "id"], dist]
    tp = int((truth["status"] == "matched").sum())
    n_calls, n_truth = len(calls), len(truth)
    prec = tp / n_calls if n_calls else np.nan
    rec = tp / n_truth if n_truth else np.nan
    f1 = 2 * prec * rec / (prec + rec) if n_calls and n_truth and (prec + rec) > 0 else np.nan
    summary = dict(matched=tp, calls=n_calls, truth=n_truth, not_in_truth=n_calls - tp,
                   missed=n_truth - tp, precision=prec, recall=rec, f1=f1)
    return calls, truth, summary


def meth_difference(a: pd.DataFrame, b: pd.DataFrame, value_col: str = "pct", min_n: int = 2) -> pd.DataFrame:
    """
    Per-bin difference a - b between two rebin() outputs made with the same windows and bin count
    (so bins line up). Bins with fewer than min_n CpGs in either track are dropped. The NaN gap rows
    between windows are dropped (a bar chart needs no line breaks, and NaN keys must not be merged).
    Returns chrom, pos, x, diff, n (the smaller CpG count).
    """
    cols = ["chrom", "pos", "x", value_col, "n"]
    if a is None or b is None or a.empty or b.empty:
        return pd.DataFrame(columns=["chrom", "pos", "x", "diff", "n"])
    a, b = a[a["pos"].notna()], b[b["pos"].notna()]
    m = a[cols].merge(b[["chrom", "pos", value_col, "n"]], on=["chrom", "pos"], suffixes=("_a", "_b"))
    m = m[(m["n_a"] >= min_n) & (m["n_b"] >= min_n)]
    return pd.DataFrame({"chrom": m["chrom"], "pos": m["pos"], "x": m["x"],
                         "diff": m[f"{value_col}_a"] - m[f"{value_col}_b"],
                         "n": np.minimum(m["n_a"], m["n_b"])}).reset_index(drop=True)
