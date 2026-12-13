"""
genomeloom-demo - write small, realistic fake wf-human-variation outputs so the
viewer can be developed on a laptop without running the pipeline.

Planted events (hg38-like coordinates):
  * chr8 ~127.5-128.3 Mb   focal amplification, CN 8 (DUP junction + chr8-chr14 translocation)
  * chr8 ~124.0-124.6 Mb   heterozygous deletion, CN 1
  * chr14 ~105.6 Mb        partner of the translocation
  * chr8 ~127.73 Mb        promoter CpG island, hypomethylated only on haplotype 1
  * an inversion, some insertions and a few low-support / non-PASS calls

Usage:  genomeloom-demo [outdir] [alias] [--somatic]     (or: python -m genomeloom.make_test_data ...)
        --somatic also writes wf-somatic-variation style files (Severus SV VCF with tumour and
        normal columns, tumour/normal mosdepth and bedMethyl) under the same alias.
"""
import gzip
import os
import sys

import numpy as np

rng = np.random.default_rng(7)
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
SOMATIC = "--somatic" in sys.argv
OUT = ARGS[0] if len(ARGS) > 0 else "test_data"
ALIAS = ARGS[1] if len(ARGS) > 1 else "SAMPLE"
os.makedirs(OUT, exist_ok=True)

REGIONS = {"chr8": (118_000_000, 136_000_000), "chr14": (100_000_000, 108_000_000)}
CN_TRUTH = [  # chrom, start, end, cn
    ("chr8", 124_000_000, 124_600_000, 1),
    ("chr8", 127_500_000, 128_300_000, 8),
    ("chr14", 105_600_000, 105_900_000, 3),
]
DEPTH_PER_COPY = 15.0   # ~30x diploid


def cn_of(chrom, pos):
    for c, s, e, cn in CN_TRUTH:
        if c == chrom and s <= pos < e:
            return cn
    return 2


def bias(pos):
    """Smooth bin-specific coverage bias (think GC / mappability), shared by tumour and normal."""
    return 1 + 0.22 * np.sin(pos / 1.7e5) + 0.1 * np.sin(pos / 2.3e4)


def gz(name):
    return gzip.open(os.path.join(OUT, name), "wt")


# --- mosdepth regions.bed.gz (1 kb bins) -----------------------------------
with gz(f"{ALIAS}.regions.bed.gz") as fh:
    for chrom, (s, e) in REGIONS.items():
        for b in range(s, e, 1000):
            lam = DEPTH_PER_COPY * cn_of(chrom, b + 500) * bias(b)
            fh.write(f"{chrom}\t{b}\t{b+1000}\t{rng.normal(lam, np.sqrt(lam) * 1.3):.2f}\n")

# --- Sniffles2-style SV VCF ------------------------------------------------
hdr = """##fileformat=VCFv4.2
##source=Sniffles2_2.4
##contig=<ID=chr8,length=145138636>
##contig=<ID=chr14,length=107043718>
##ALT=<ID=DEL,Description="Deletion">
##ALT=<ID=DUP,Description="Duplication">
##ALT=<ID=INV,Description="Inversion">
##ALT=<ID=INS,Description="Insertion">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variation">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length of the SV">
##INFO=<ID=END,Number=1,Type=Integer,Description="End position">
##INFO=<ID=SUPPORT,Number=1,Type=Integer,Description="Number of reads supporting the SV">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">
##FORMAT=<ID=DR,Number=1,Type=Integer,Description="Reference reads">
##FORMAT=<ID=DV,Number=1,Type=Integer,Description="Variant reads">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{a}
""".format(a=ALIAS)
svs = [
    # chrom, pos, id, alt, filter, info, gt
    ("chr8", 124_000_000, "Sniffles2.DEL.1", "<DEL>", "PASS",
     "PRECISE;SVTYPE=DEL;SVLEN=-600000;END=124600000;SUPPORT=14", "0/1"),
    ("chr8", 127_500_000, "Sniffles2.DUP.1", "<DUP>", "PASS",
     "PRECISE;SVTYPE=DUP;SVLEN=800000;END=128300000;SUPPORT=61", "0/1"),
    ("chr8", 127_900_000, "Sniffles2.BND.1", "N[chr14:105600000[", "PASS",
     "PRECISE;SVTYPE=BND;SUPPORT=38", "0/1"),
    ("chr8", 128_300_000, "Sniffles2.BND.2", "[chr14:105900000[N", "PASS",
     "PRECISE;SVTYPE=BND;SUPPORT=33", "0/1"),
    ("chr8", 131_200_000, "Sniffles2.INV.1", "<INV>", "PASS",
     "PRECISE;SVTYPE=INV;SVLEN=450000;END=131650000;SUPPORT=19", "0/1"),
    ("chr8", 133_000_000, "Sniffles2.BND.3", "N[chr3:60000000[", "PASS",
     "IMPRECISE;SVTYPE=BND;SUPPORT=11", "0/1"),
    ("chr8", 121_000_000, "Sniffles2.DEL.2", "<DEL>", "GT",
     "IMPRECISE;SVTYPE=DEL;SVLEN=-12000;END=121012000;SUPPORT=3", "0/1"),
    ("chr14", 103_000_000, "Sniffles2.DEL.3", "<DEL>", "PASS",
     "PRECISE;SVTYPE=DEL;SVLEN=-35000;END=103035000;SUPPORT=17", "1/1"),
]
for p in rng.integers(119_000_000, 135_000_000, 6):
    svs.append(("chr8", int(p), f"Sniffles2.INS.{p}", "<INS>", "PASS",
                f"PRECISE;SVTYPE=INS;SVLEN={rng.integers(60, 6000)};END={p};SUPPORT={rng.integers(8, 25)}",
                "0/1"))
svs.sort(key=lambda r: (r[0], r[1]))
with gz(f"{ALIAS}.wf_sv.vcf.gz") as fh:
    fh.write(hdr)
    for c, p, i, alt, flt, info, gt in svs:
        fh.write(f"{c}\t{p}\t{i}\tN\t{alt}\t60\t{flt}\t{info}\tGT:GQ:DR:DV\t{gt}:60:20:15\n")

# --- Spectre-style CNV VCF -------------------------------------------------
with gz(f"{ALIAS}.wf_cnv.vcf.gz") as fh:
    fh.write("##fileformat=VCFv4.2\n##source=Spectre\n"
             '##FORMAT=<ID=CN,Number=1,Type=Float,Description="Copy number">\n'
             f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{ALIAS}\n")
    for k, (c, s, e, cn) in enumerate(CN_TRUTH):
        t = "DEL" if cn < 2 else "DUP"
        # last record deliberately has no CN, to exercise the DEL->1 / DUP->3 fallback
        fmt, val = ("GT:CN", f"0/1:{cn}") if k < 2 else ("GT", "0/1")
        fh.write(f"{c}\t{s}\tSpectre.{t}.{k}\tN\t<{t}>\t.\tPASS\t"
                 f"SVTYPE={t};END={e};SVLEN={e-s}\t{fmt}\t{val}\n")

# --- modkit bedMethyl: aggregate + HP1 + HP2 --------------------------------
ISLAND = ("chr8", 127_725_000, 127_745_000)   # promoter, hypomethylated on HP1 only


def write_bedmethyl(name, hp):
    with gz(name) as fh:
        for chrom, (s, e) in REGIONS.items():
            for p in range(s, e, 400):
                in_island = chrom == ISLAND[0] and ISLAND[1] <= p < ISLAND[2]
                base = 0.80
                if in_island:
                    base = {1: 0.05, 2: 0.85, 0: 0.45}[hp]
                cov = max(1, int(rng.poisson(DEPTH_PER_COPY * (1 if hp else 2) * cn_of(chrom, p) / 2)))
                nmod = rng.binomial(cov, base)
                pct = 100 * nmod / cov
                # modkit (pre --only-tabs): first 10 columns tab separated, rest space separated
                fh.write(f"{chrom}\t{p}\t{p+1}\tm\t{cov}\t+\t{p}\t{p+1}\t255,0,0\t{cov} "
                         f"{pct:.2f} {nmod} {cov-nmod} 0 0 0 0 0\n")
                # a 5hmC row too, which must be filtered out
                fh.write(f"{chrom}\t{p}\t{p+1}\th\t{cov}\t+\t{p}\t{p+1}\t255,0,0\t{cov} "
                         f"3.00 0 {cov} 0 0 0 0 0\n")


write_bedmethyl(f"{ALIAS}.wf_mods.bedmethyl.gz", 0)
write_bedmethyl(f"{ALIAS}.wf_mods.1.bedmethyl.gz", 1)
write_bedmethyl(f"{ALIAS}.wf_mods.2.bedmethyl.gz", 2)

print(f"Wrote test files to {OUT}/:")
for f in sorted(os.listdir(OUT)):
    print(f"  {f}  ({os.path.getsize(os.path.join(OUT, f))/1e6:.1f} MB)")

# --- small GTF (APPROXIMATE hg38 gene spans, for testing only - use GENCODE for real work) ---
GENES = [  # chrom, name, start, end, strand, type
    ("chr8", "ZHX2", 122_781_000, 122_974_000, "+", "protein_coding"),
    ("chr8", "DERL1", 122_013_000, 122_058_000, "-", "protein_coding"),
    ("chr8", "TBC1D31", 123_096_000, 123_188_000, "+", "protein_coding"),
    ("chr8", "FAM83A", 123_179_000, 123_210_000, "+", "protein_coding"),
    ("chr8", "ZHX1", 123_248_000, 123_275_000, "-", "protein_coding"),
    ("chr8", "ATAD2", 123_320_000, 123_416_000, "-", "protein_coding"),
    ("chr8", "FBXO32", 123_497_000, 123_541_000, "-", "protein_coding"),
    ("chr8", "ANXA13", 123_680_000, 123_737_000, "-", "protein_coding"),
    ("chr8", "FAM91A1", 123_768_000, 123_817_000, "+", "protein_coding"),
    ("chr8", "FER1L6", 123_852_000, 124_197_000, "+", "protein_coding"),
    ("chr8", "TMEM65", 124_310_000, 124_372_000, "-", "protein_coding"),
    ("chr8", "RNF139", 124_474_000, 124_487_000, "+", "protein_coding"),
    ("chr8", "TATDN1", 124_488_000, 124_539_000, "-", "protein_coding"),
    ("chr8", "NDUFB9", 124_539_000, 124_551_000, "+", "protein_coding"),
    ("chr8", "MTSS1", 124_551_000, 124_728_000, "-", "protein_coding"),
    ("chr8", "SQLE", 124_998_000, 125_022_000, "+", "protein_coding"),
    ("chr8", "NSMCE2", 125_091_000, 125_367_000, "+", "protein_coding"),
    ("chr8", "TRIB1", 125_430_000, 125_438_000, "+", "protein_coding"),
    ("chr8", "LRATD2", 126_552_000, 126_558_000, "-", "protein_coding"),
    ("chr8", "CASC8", 127_289_000, 127_482_000, "-", "lncRNA"),
    ("chr8", "CASC11", 127_686_000, 127_738_000, "-", "lncRNA"),
    ("chr8", "MYC", 127_735_434, 127_742_951, "+", "protein_coding"),
    ("chr8", "PVT1", 127_794_533, 128_101_253, "+", "lncRNA"),
    ("chr8", "CCDC26", 129_351_000, 130_000_000, "-", "lncRNA"),
    ("chr8", "GSDMC", 129_708_000, 129_786_000, "-", "protein_coding"),
    ("chr8", "CYRIB", 129_841_000, 130_005_000, "-", "protein_coding"),
    ("chr8", "ASAP1", 130_052_000, 130_443_000, "-", "protein_coding"),
    ("chr8", "ADCY8", 130_780_000, 131_040_000, "-", "protein_coding"),
    ("chr8", "EFR3A", 131_904_000, 132_008_000, "+", "protein_coding"),
    ("chr8", "KCNQ3", 132_120_000, 132_481_000, "-", "protein_coding"),
    ("chr8", "TG", 132_866_000, 133_134_000, "+", "protein_coding"),
    ("chr8", "CCN4", 133_191_000, 133_231_000, "+", "protein_coding"),
    ("chr8", "NDRG1", 133_237_000, 133_302_000, "-", "protein_coding"),
    ("chr8", "ST3GAL1", 133_454_000, 133_571_000, "-", "protein_coding"),
    ("chr14", "AKT1", 104_769_000, 104_795_000, "-", "protein_coding"),
    ("chr14", "INF2", 104_681_000, 104_722_000, "+", "protein_coding"),
    ("chr14", "GPR132", 105_046_000, 105_065_000, "-", "protein_coding"),
    ("chr14", "JAG2", 105_140_000, 105_167_000, "-", "protein_coding"),
    ("chr14", "BRF1", 105_209_000, 105_313_000, "-", "protein_coding"),
    ("chr14", "PACS2", 105_302_000, 105_398_000, "+", "protein_coding"),
    ("chr14", "MTA1", 105_420_000, 105_474_000, "+", "protein_coding"),
    ("chr14", "TMEM121", 105_524_000, 105_531_000, "+", "protein_coding"),
    ("chr14", "IGHA2", 105_586_000, 105_588_000, "-", "IG_C_gene"),
    ("chr14", "IGHE", 105_597_000, 105_601_000, "-", "IG_C_gene"),
    ("chr14", "IGHG4", 105_620_000, 105_626_000, "-", "IG_C_gene"),
    ("chr14", "IGHG2", 105_639_000, 105_644_000, "-", "IG_C_gene"),
    ("chr14", "IGHA1", 105_703_000, 105_708_000, "-", "IG_C_gene"),
    ("chr14", "IGHG1", 105_741_000, 105_743_000, "-", "IG_C_gene"),
    ("chr14", "IGHG3", 105_769_000, 105_771_000, "-", "IG_C_gene"),
    ("chr14", "IGHD", 105_836_000, 105_845_000, "-", "IG_C_gene"),
    ("chr14", "IGHM", 105_851_000, 105_856_000, "-", "IG_C_gene"),
]
with gz("genes.gtf.gz") as fh:
    fh.write("##description: synthetic test annotation (approximate coordinates)\n")
    for k, (c, n, s, e, strand, gtype) in enumerate(GENES):
        gid = f"ENSGTEST{k:05d}"
        n_tx = 2 if n == "MYC" else 1          # MYC gets a decoy longer non-canonical transcript
        for t in range(n_tx):
            tid = f"ENSTTEST{k:05d}{t}"
            canon = ' tag "Ensembl_canonical";' if t == 0 else ""
            ts, te = (s, e) if t == 0 else (s - 2000, e + 1500)
            attr = (f'gene_id "{gid}"; transcript_id "{tid}"; gene_type "{gtype}"; '
                    f'gene_name "{n}";{canon}')
            fh.write(f"{c}\tTEST\tgene\t{ts}\t{te}\t.\t{strand}\t.\t{attr}\n" if t == 0 else "")
            fh.write(f"{c}\tTEST\ttranscript\t{ts}\t{te}\t.\t{strand}\t.\t{attr}\n")
            n_ex = 3 if n == "MYC" else int(rng.integers(2, 14))
            if n == "MYC" and t == 0:
                ex = [(127_735_434, 127_736_623), (127_738_248, 127_739_019), (127_740_396, 127_742_951)]
            else:
                inner = np.sort(rng.integers(ts + 300, te - 300, max(0, n_ex - 2)))
                starts = [ts] + list(inner) + [te - 250]
                ex = [(int(a), int(min(a + rng.integers(80, 400), te))) for a in starts]
            for a, b in ex:
                fh.write(f"{c}\tTEST\texon\t{a}\t{b}\t.\t{strand}\t.\t{attr}\n")
print("  genes.gtf.gz (synthetic, approximate coordinates)")

# --- wf-somatic-variation style outputs ------------------------------------
if SOMATIC:
    # Severus: no INFO SUPPORT; read support is FORMAT DV, one column per sample (tumour, normal)
    with gz(f"{ALIAS}.wf-somatic-sv.vcf.gz") as fh:
        fh.write(hdr.replace("Sniffles2_2.4", "Severus").rstrip("\n").rsplit("\t", 1)[0]
                 + f"\t{ALIAS}_tumor\t{ALIAS}_normal\n")
        for c, p, i, alt, flt, info, gt in svs:
            sup = int(info.split("SUPPORT=")[1].split(";")[0])
            info2 = ";".join(x for x in info.split(";") if not x.startswith("SUPPORT="))
            fh.write(f"{c}\t{p}\t{i.replace('Sniffles2', 'severus')}\tN\t{alt}\t60\t{flt}\t{info2}\t"
                     f"GT:GQ:VAF:DR:DV\t0/1:60:0.4:20:{sup}\t0/0:60:0:30:0\n")
    with gz(f"{ALIAS}_tumor.regions.bed.gz") as fh, gz(f"{ALIAS}_normal.regions.bed.gz") as fn:
        for chrom, (s, e) in REGIONS.items():
            for b in range(s, e, 1000):
                lam_t = DEPTH_PER_COPY * cn_of(chrom, b + 500) * bias(b)
                lam_n = DEPTH_PER_COPY * 2 * bias(b)
                fh.write(f"{chrom}\t{b}\t{b+1000}\t{rng.normal(lam_t, np.sqrt(lam_t)):.2f}\n")
                fn.write(f"{chrom}\t{b}\t{b+1000}\t{rng.normal(lam_n, np.sqrt(lam_n)):.2f}\n")
    import shutil
    shutil.copy(os.path.join(OUT, f"{ALIAS}.wf_mods.1.bedmethyl.gz"),        # hypomethylated island
                os.path.join(OUT, f"{ALIAS}.wf-somatic-mod.tumor.bedmethyl.gz"))
    shutil.copy(os.path.join(OUT, f"{ALIAS}.wf_mods.2.bedmethyl.gz"),
                os.path.join(OUT, f"{ALIAS}.wf-somatic-mod.normal.bedmethyl.gz"))
    print("  + wf-somatic-variation style files")
