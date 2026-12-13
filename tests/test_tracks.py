"""Parser / geometry tests. Run: pytest -q  (generates test data into a temp dir)."""
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from genomeloom import tracks as T  # noqa: E402


@pytest.fixture(scope="session")
def data(tmp_path_factory):
    d = tmp_path_factory.mktemp("data")
    subprocess.run([sys.executable, "-m", "genomeloom.make_test_data", str(d), "S"], check=True,
                   capture_output=True, cwd=ROOT)
    return d


@pytest.fixture
def wins():
    return T.parse_windows("chr8:122e6-134e6\n14:104.5e6-106.5e6")


def test_windows_layout():
    w = T.parse_windows("chr1:1,000-2,000, chr2:5e3-6e3")
    assert [x.start for x in w] == [1000, 5000]
    assert w[1].offset > w[0].offset + w[0].width          # gap between windows
    with pytest.raises(ValueError):
        T.parse_windows("chr1:2000-1000")


def test_chrom_normalisation(wins):
    assert T.norm_chrom("chr14") == T.norm_chrom("14")
    assert not np.isnan(T.to_global(wins, "chr14", [105e6])[0])
    assert np.isnan(T.to_global(wins, "chr8", [200e6])[0])


@pytest.mark.parametrize("alt,expected", [
    ("N[chr2:100[", ("chr2", 100, "L", "R")),
    ("N]chr2:100]", ("chr2", 100, "L", "L")),
    ("]chr2:100]N", ("chr2", 100, "R", "L")),
    ("[chr2:100[N", ("chr2", 100, "R", "R")),
])
def test_bnd_orientation(alt, expected):
    assert T.bnd_orientation(alt) == expected


def test_sv_vcf(data):
    sv = T.parse_sv_vcf(str(data / "S.wf_sv.vcf.gz"))
    assert "GT" not in set(sv["filter"])                     # non-PASS dropped
    dup = sv[sv.svtype == "DUP"].iloc[0]
    assert (dup.side1, dup.side2) == ("R", "L")
    assert len(sv[sv.svtype == "INV"]) == 2                  # INV -> two junctions
    bnd = sv[sv.id == "Sniffles2.BND.1"].iloc[0]
    assert (bnd.chrom2, bnd.pos2) == ("chr14", 105_600_000)


def test_cn_segments_and_baseline(data, wins):
    seg = T.read_cn_segments(str(data / "S.wf_cnv.vcf.gz"), wins)
    assert sorted(seg.cn) == [1, 3, 8]                       # last record: DUP fallback -> 3
    full = T.fill_baseline(seg, wins, 2)
    for w in wins:                                           # profile covers each window exactly
        s = full[full.chrom == w.chrom]
        assert s.start.min() == w.start and s.end.max() == w.end
        assert (s.start.iloc[1:].values == s.end.iloc[:-1].values).all()


def test_bedmethyl_uses_percent_column(data, wins):
    m = T.read_bedmethyl(str(data / "S.wf_mods.1.bedmethyl.gz"), wins)
    assert set(m["mod"]) == {"m"}                            # 5hmC rows filtered
    island = m[(m.chrom == "chr8") & m.start.between(127_726_000, 127_744_000)]
    assert island.pct.mean() < 20 and m.pct.mean() > 70


def test_region_overlap_keeps_edge_features(data):
    w = T.parse_windows("chr8:124,300,000-124,400,000")      # inside the 124.0-124.6 Mb deletion
    seg = T.read_cn_segments(str(data / "S.wf_cnv.vcf.gz"), w)
    assert len(seg) == 1 and seg.cn.iloc[0] == 1


def test_median_depth(data):
    assert 28 <= T.genome_median_depth(str(data / "S.regions.bed.gz")) <= 32


def test_junction_geometry_attaches_to_cn(data, wins):
    sv = T.parse_sv_vcf(str(data / "S.wf_sv.vcf.gz"))
    cn = T.fill_baseline(T.read_cn_segments(str(data / "S.wf_cnv.vcf.gz"), wins), wins, 2)
    g = T.junction_geometry(sv, wins, cn, 2, 2.5)
    dup = next(a for a in g["arcs"] if a["svtype"] == "DUP")
    assert dup["ys"][0] == 8 and dup["ys"][-1] == 8          # DUP sits on the gained segment
    dele = next(a for a in g["arcs"] if a["svtype"] == "DEL")
    assert dele["ys"][0] == 2                                # DEL attaches to flanks, over the loss
    assert any("chr3" in s["partner"] for s in g["stubs"])


def test_genes_canonical_and_hits(data, wins):
    g, e = T.read_genes(str(data / "genes.gtf.gz"))
    g = T.prepare_genes(g)
    myc = g[g.name == "MYC"].iloc[0]
    assert myc.start == 127_735_433                          # canonical, not the longer decoy
    assert T.genes_at(g, "chr8", 127_900_000) == "PVT1"
    hits = T.breakpoint_hits(g, [("chr8", 127_900_000)])
    assert set(g[hits].name) == {"PVT1"}


def test_junction_region():
    assert T.junction_region("chr8", 100_000, "chr8", 200_000, 1000) == "chr8:99,000-201,000"
    assert "\n" in T.junction_region("chr8", 1, "chr14", 5, 10)


def test_axis_ticks_unique(wins):
    _, text = T.axis_ticks(T.parse_windows("chr14:105,550,000-105,950,000"))
    assert len(text) == len(set(text))


def test_cn_refined_from_depth(data, wins):
    seg = T.read_cn_segments(str(data / "S.wf_cnv.vcf.gz"), wins)
    # pretend the caller gave no CN for the amplicon either
    seg.loc[seg.cn == 8, ["cn", "cn_source"]] = [3.0, "guess"]
    depth = T.read_depth(str(data / "S.regions.bed.gz"), wins)
    depth["cn_est"] = 2 * depth["depth"] / T.genome_median_depth(str(data / "S.regions.bed.gz"))
    ref = T.refine_cn_from_depth(seg, depth)
    amp = ref[ref.start == 127_500_000].iloc[0]
    assert (amp.cn, amp.cn_source) == (8.0, "depth")
    chr14 = ref[ref.chrom == "chr14"].iloc[0]                # the record written without CN
    assert (chr14.cn, chr14.cn_source) == (3.0, "depth")


@pytest.fixture(scope="session")
def somatic(tmp_path_factory):
    d = tmp_path_factory.mktemp("somatic")
    subprocess.run([sys.executable, "-m", "genomeloom.make_test_data", str(d), "C", "--somatic"],
                   check=True, capture_output=True, cwd=ROOT)
    return d


def test_severus_support_from_format_dv(somatic):
    sv = T.parse_sv_vcf(str(somatic / "C.wf-somatic-sv.vcf.gz"), min_support=5)
    dup = sv[sv.svtype == "DUP"].iloc[0]
    assert dup.support == 61                                 # max DV over tumour/normal columns
    assert len(sv) > 5


def test_truth_set_without_support_is_kept(tmp_path):
    p = tmp_path / "truth.vcf"
    p.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                 "chr8\t100\tt1\tN\t<DEL>\t.\t.\tSVTYPE=DEL;END=5000\n")
    sv = T.parse_sv_vcf(str(p), pass_only=False, min_support=5)
    assert len(sv) == 1 and np.isnan(sv.support.iloc[0])


def test_tumour_normal_ratio_removes_shared_bias(somatic):
    w = T.parse_windows("chr8:122.2e6-123.9e6")              # CN 2 stretch with bin bias
    t = T.read_depth(str(somatic / "C_tumor.regions.bed.gz"), w)
    n = T.read_depth(str(somatic / "C_normal.regions.bed.gz"), w)
    mt = T.genome_median_depth(str(somatic / "C_tumor.regions.bed.gz"))
    mn = T.genome_median_depth(str(somatic / "C_normal.regions.bed.gz"))
    t["cn_est"] = 2 * t.depth / mt
    r = T.tumour_normal_cn(t, n, mt, mn, 2)
    b_only = T.rebin(t, w, "cn_est", 60).cn_est.std()
    b_ratio = T.rebin(r, w, "cn_est", 60).cn_est.std()
    assert b_ratio < 0.7 * b_only
    assert abs(r.cn_est.median() - 2) < 0.15


# Lines copied from the real COLO829 files (wf-somatic-variation SV VCF and the hg38 truth set)
REAL_SOMATIC = (
    "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCOLO829\n"
    "chr1\t16634232\ti_3\tC\t<INS>\t.\tPASS\tEND=16634256;SVTYPE=INS;SVINSLEN=348\t"
    "DP:AF:AD:NDP:NAF:NAD\t139:0.0504:7:307:0.0033:1\n"
    "chr1\t33053495\tr_0_0\tA\tAAA[CHR6:2919923[\t.\tPASS\tSVTYPE=BND;MATEID=r_0_1;SVINSLEN=2\t"
    "DP:AF:AD:NDP:NAF:NAD\t123:0.0569:7:137:0:0\n"
    "chr6\t2919923\tr_0_1\tC\t]CHR1:33053495]AAC\t.\tPASS\tSVTYPE=BND;MATEID=r_0_0;SVINSLEN=2\t"
    "DP:AF:AD:NDP:NAF:NAD\t120:0.06:7:130:0:0\n")
REAL_TRUTH = (
    "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCOLO829\n"
    "X\t34041661\ttruthset_68_1\tC\tC[X:34044588[\t.\tPASS\tSVLEN=2927;SVTYPE=DEL\tGT\t1/1\n"
    "X\t34044588\ttruthset_68_2\tG\t]X:34041661]C\t.\tPASS\tSVLEN=2927;SVTYPE=DEL\tGT\t1/1\n")


def test_real_somatic_vcf(tmp_path):
    p = tmp_path / "s.vcf"
    p.write_text(REAL_SOMATIC)
    sv = T.parse_sv_vcf(str(p), min_support=5)
    assert list(sv.svtype) == ["INS", "BND"]                 # mate record r_0_1 not drawn twice
    bnd = sv[sv.svtype == "BND"].iloc[0]
    assert (bnd.chrom2, bnd.pos2, bnd.side1, bnd.side2) == ("chr6", 2919923, "L", "R")
    assert bnd.support == 7                                  # tumour AD
    assert len(T.parse_sv_vcf(str(p), min_support=8)) == 0


def test_real_truth_breakend_dels(tmp_path):
    p = tmp_path / "t.vcf"
    p.write_text(REAL_TRUTH)
    sv = T.parse_sv_vcf(str(p), pass_only=False)
    assert len(sv) == 1                                      # pair -> one junction
    d = sv.iloc[0]
    assert (d.svtype, d.chrom1, d.pos1, d.pos2, d.side1, d.side2) == ("DEL", "X", 34041661, 34044588, "L", "R")
    w = T.parse_windows("chrX:34.0e6-34.1e6")                # 'X' and 'chrX' match
    g = T.junction_geometry(sv, w, None, 0, 1)
    assert len(g["arcs"]) == 1


def test_cn_axis_top_ignores_gap_rows():
    # COLO829 bug: coverage only (no CNV calls) + the NaN gap rows from rebin() made the
    # axis top NaN, so the coverage dots were clipped away and never drawn.
    w = T.parse_windows("chr1:0-1e6\nchr6:0-1e6")
    df = pd.DataFrame({"chrom": ["chr1"] * 10 + ["chr6"] * 10,
                       "start": list(range(0, 1_000_000, 100_000)) * 2,
                       "end": list(range(100_000, 1_100_000, 100_000)) * 2,
                       "cn_est": [2.0] * 10 + [5.0] * 10})
    pts = T.rebin(df, w, "cn_est", n_bins=20)
    assert pts["cn_est"].isna().any()                        # gap rows are there
    top = T.cn_axis_top(pd.DataFrame(), pts, 2)
    assert np.isfinite(top) and 4.9 < top < 5.1


def test_dense_gene_mode(data, wins):
    g, e = T.read_genes(str(data / "genes.gtf.gz"))
    g = T.prepare_genes(g)
    lay = T.gene_layout(g, e, wins, [("chr8", 127_900_000)], set(), dense_threshold=10)
    assert lay["dense"] and lay["n_genes"] > 10
    assert [l["name"] for l in lay["labels"]] == ["PVT1"]    # only the flagged gene is drawn
    cx, counts, bw = lay["density"]
    assert counts.sum() == len(g[T.overlaps_any(g, wins)]) and bw > 0
    assert not T.gene_layout(g, e, wins, [], set(), dense_threshold=1000)["dense"]


def test_short_arcs_are_widened_but_keep_true_breakpoints():
    import pandas as pd
    w = T.parse_windows("chr1:1-249e6")
    sv = pd.DataFrame([dict(chrom1="chr1", pos1=100_000_000, side1="L", chrom2="chr1",
                            pos2=100_050_000, side2="R", svtype="DEL", svlen=50_000,
                            support=10, id="d1", filter="PASS")])
    a = T.junction_geometry(sv, w, None, 2, 2.5)["arcs"][0]
    assert a["xs"][-1] - a["xs"][0] >= 0.006 * 249e6 * 0.99    # visible foot
    t0, t1 = a["true_x"]
    assert t1 - t0 == 50_000                                 # guide lines use the real ends


def test_cytoband_shading(tmp_path):
    p = tmp_path / "cytoBand.txt"
    p.write_text("chr1\t121700000\t123400000\tp11.1\tacen\n"
                 "chr1\t123400000\t125100000\tq11\tacen\n"
                 "chr1\t125100000\t143200000\tq12\tgvar\n"
                 "chr1\t143200000\t147500000\tq21.1\tgneg\n")
    sh = T.cyto_shading(T.read_cytobands(str(p)), T.parse_windows("1:100e6-150e6"))
    kinds = {d["stain"]: (d["x0"], d["x1"]) for d in sh}
    assert kinds["acen"] == (21_700_000, 25_100_000)         # two acen bands merged
    assert kinds["gvar"] == (25_100_000, 43_200_000)
    assert len(sh) == 2


def test_arcs_attach_to_flank_coverage_without_cn_segments():
    # COLO829 1q: no CNV calls, coverage says CN 2 on 1p and CN 4 on 1q; baseline ploidy 3.
    starts = np.arange(0, 2_000_000, 50_000)
    cov = pd.DataFrame({"chrom": "chr1", "start": starts, "end": starts + 50_000,
                        "cn_est": np.where(starts < 1_000_000, 2.0, 4.0)})
    sv = pd.DataFrame([dict(chrom1="chr1", pos1=1_500_000, side1="L", chrom2="chr1",
                            pos2=1_600_000, side2="R", svtype="DEL", svlen=100_000,
                            support=10, id="d", filter="PASS")])
    w = T.parse_windows("chr1:0-2e6")
    a = T.junction_geometry(sv, w, None, 3.0, 1.0, cov=cov)["arcs"][0]
    assert a["ys"][0] == 4.0 and a["ys"][-1] == 4.0          # on the 1q level, not baseline 3
    assert T.junction_geometry(sv, w, None, 3.0, 1.0)["arcs"][0]["ys"][0] == 3.0
    look = T.CoverageCN(cov)
    assert look("1", 1_000_000, "L", 3) == 2.0 and look("1", 1_000_000, "R", 3) == 4.0
    assert look("chr2", 5, "L", 3) == 3                      # no coverage -> default


def test_padded_regions():
    w = T.parse_windows("chr1:207,757,884-207,891,472\nchr6:100-200")
    p = T.parse_windows(T.padded_regions(w, 1_000_000))
    assert (p[0].start, p[0].end) == (206_757_884, 208_891_472)
    assert p[1].start == 0                                   # clipped at 0


def _j(id_, c1, p1, c2=None, p2=np.nan, svtype="BND", svlen=np.nan):
    return dict(id=id_, chrom1=c1, pos1=p1, chrom2=c2, pos2=p2, side1="L", side2="R",
                svtype=svtype, svlen=svlen, support=10, filter="PASS")


def test_compare_sv():
    calls = pd.DataFrame([
        _j("c_del", "chr1", 1_000_400, "chr1", 5_000_000, "DEL"),     # truth t_del, 400 bp off
        _j("c_tra", "chr6", 2_919_923, "chr1", 33_053_495),           # ends swapped vs truth
        _j("c_ins", "chr2", 500_100, svtype="INS", svlen=300),
        _j("c_fp", "chr3", 10_000, "chr3", 90_000, "DEL"),
        _j("c_dup2", "chr1", 1_000_900, "chr1", 5_000_100, "BND"),    # 2nd call on t_del: FP
    ])
    truth = pd.DataFrame([
        _j("t_del", "1", 1_000_000, "1", 5_000_000, "DEL"),           # '1' vs 'chr1'
        _j("t_tra", "1", 33_053_500, "6", 2_919_900),
        _j("t_ins", "2", 500_000, svtype="INS", svlen=320),
        _j("t_miss", "X", 100_000, "X", 300_000, "DEL"),
        _j("t_far", "chr3", 10_000, "chr3", 95_000, "DEL"),           # 5 kb off at one end
    ])
    c, t, s = T.compare_sv(calls, truth, tol=1000)
    st = dict(zip(c.id, c.status))
    assert st == {"c_del": "matched", "c_tra": "matched", "c_ins": "matched",
                  "c_fp": "not in truth", "c_dup2": "not in truth"}
    tt = t.set_index("id")
    assert tt.loc["t_del", "call_id"] == "c_del"                     # closest call wins
    assert tt.loc["t_miss", "status"] == "missed" and np.isnan(tt.loc["t_miss", "nearest"])
    assert tt.loc["t_far", "nearest"] == 5000                         # hint: raise the tolerance
    assert (s["matched"], s["calls"], s["truth"]) == (3, 5, 5)
    assert abs(s["precision"] - 0.6) < 1e-9 and abs(s["recall"] - 0.6) < 1e-9
    _, t2, s2 = T.compare_sv(calls, truth, tol=6000)
    assert s2["matched"] == 4                                         # t_far now found
    e = T.compare_sv(calls.iloc[:0], truth)[2]
    assert e["matched"] == 0 and e["precision"] != e["precision"]     # NaN, not a crash


def test_sv_span():
    sv = pd.DataFrame([_j("a", "chr1", 100, "chr1", 600, "DEL"), _j("b", "chr1", 1, "chr2", 5),
                       _j("c", "chr1", 5, svtype="INS", svlen=40)])
    assert list(T.sv_span(sv)) == [500, np.inf, 40]


def test_meth_difference():
    w = T.parse_windows("chr1:0-1e6\nchr2:0-1e6")
    rows = []
    for c in ("chr1", "chr2"):
        for i in range(0, 1_000_000, 10_000):
            rows.append(dict(chrom=c, start=i, end=i + 2, pct=80.0, valid_cov=10))
    base = pd.DataFrame(rows)
    hp1, hp2 = base.copy(), base.copy()
    hp2.loc[(hp2.chrom == "chr1") & (hp2.start < 300_000), "pct"] = 30.0     # HP2 hypomethylated there
    hp2 = hp2[~((hp2.chrom == "chr2") & (hp2.start >= 500_000))]            # HP2 has no CpGs here
    a = T.rebin(hp1, w, "pct", 100, weight_col="valid_cov")
    b = T.rebin(hp2, w, "pct", 100, weight_col="valid_cov")
    d = T.meth_difference(a, b, min_n=1)
    chr1 = d[(d.chrom == "chr1") & d["pos"].notna()]
    assert (chr1[chr1["pos"] < 290_000]["diff"] == 50).all()                 # HP1 - HP2
    assert (chr1[chr1["pos"] > 310_000]["diff"] == 0).all()
    assert d[(d.chrom == "chr2") & (d["pos"] > 510_000)].empty               # no HP2 -> no bin
    assert d["pos"].notna().all()                                            # bars: no gap rows
    assert T.meth_difference(a, pd.DataFrame()).empty


def test_rebin_breaks_lines_across_gaps():
    w = T.parse_windows("chr1:0-1e6")
    rows = [dict(chrom="chr1", start=i, end=i + 2, pct=50.0, valid_cov=10)
            for i in list(range(0, 300_000, 5_000)) + list(range(700_000, 1_000_000, 5_000))]
    df = pd.DataFrame(rows)
    plain = T.rebin(df, w, "pct", 100, weight_col="valid_cov")
    brk = T.rebin(df, w, "pct", 100, weight_col="valid_cov", break_gap=4)
    inner = lambda d: d.iloc[:-1]                                           # last row is the window-end NaN
    assert inner(plain)["pos"].notna().all()                                # default: untouched
    nan = np.nonzero(inner(brk)["pos"].isna().to_numpy())[0]
    assert len(nan) == 1                                                    # one break, in the 300-700 kb gap
    x = brk["x"].to_numpy()
    assert 300_000 <= x[nan[0]] <= 700_000 and x[nan[0] - 1] < 300_000 < 700_000 < x[nan[0] + 1]
