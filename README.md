# GenomeLoom viewer for wf-human-variation

Shows copy number as segments on a y-axis, with SV junctions drawn as arcs
between breakpoints (gTrack/JaBbA style). Haplotype-resolved methylation sits
underneath, with breakpoint guide lines running through it.

![overview](docs/overview.png)

```
conda env create -f environment.yml && conda activate genomeloom   # or: pip install -r requirements.txt
python make_test_data.py test_data SAMPLE      # fake outputs: amplicon, deletion, translocation, HP1-only hypomethylation
streamlit run app.py
```

## Inputs (wf-human-variation names)
| Track | File |
|---|---|
| Junction arcs | `{alias}.wf_sv.vcf.gz` (Sniffles2; BND partners parsed from ALT) |
| CN segments | `{alias}.wf_cnv.vcf.gz` (Spectre) **or** any BED `chrom start end cn` (QDNAseq, your own caller) |
| Coverage dots | `{alias}.regions.bed.gz` (mosdepth), converted to estimated CN |
| Methylation | `{alias}.wf_mods.bedmethyl.gz`, `.1.` / `.2.` for HP1/HP2 (`--phased`) |
| Genes | GTF (GENCODE "basic" recommended) or BED12; any `*.gtf*` in the folder is picked up |

Gene track: one transcript per gene (Ensembl_canonical > MANE_Select > longest), packed into rows.
Genes containing a breakpoint are drawn in **red**, always labelled, and shown even when their type
is filtered out (e.g. PVT1 is lncRNA). The junction table lists genes at each breakend.
`test_data/genes.gtf.gz` is synthetic with approximate coordinates, so use it for testing only.

Use **Output folder** mode for real data. Files are streamed in chunks and only
rows inside your windows are kept, so a whole-genome bedMethyl doesn't need to
fit in RAM. Even faster: bgzip + `tabix -p bed` the bedMethyl and `pip install pysam`.

## Navigating
- **Click** a junction (arc dot or stub), gene label, CN segment, coverage or methylation point to zoom there.
  A junction opens both breakends (one window if they're within 3 Mb, otherwise two side by side).
  Clicking needs Streamlit >= 1.35. The "Zoom to" box above the plot works on any version.
- **Back / Zoom out (3x) / Reset** sit under the region box. Padding for click-zooms is set in the sidebar.
- **Y scale:** Linear, Square root or Log2(CN+1). The non-linear scales keep CN 1-3 readable next to an amplicon.
- Coverage dots are scaled by the genome-wide median depth (autosomes, computed once), not the view median.
  Set the depth by hand for aneuploid tumours.

## Somatic (tumour/normal) data
Outputs of **wf-somatic-variation** are recognised too: the SV VCF
(`{alias}.wf-somatic-sv.vcf.gz`; Severus in current releases, nanomonsv in older ones such as
the COLO829 2024.03 data; read support from FORMAT `DV` or `AD`), tumour and normal
mosdepth regions, and tumour/normal bedMethyl (shown as two methylation tracks).
With a matched normal, CN is estimated from the **tumour/normal depth ratio**, which removes
coverage biases shared by both samples. A truth set or second caller can be overlaid as grey
dashed arcs ("Comparison SV VCF").
`python make_test_data.py somatic_data DEMO --somatic` writes a synthetic somatic folder.

## Whole-chromosome views
- **Gene density mode:** with more than 300 genes in view (adjustable under Genes), only flagged
  genes are drawn, with a grey gene-density strip underneath.
- **Short events stay visible:** arcs narrower than 0.6% of the view are widened around their
  midpoint. Hover, the junction table and the dotted guide lines still use the true breakpoints.
- **Centromeres / heterochromatin:** give a UCSC cytoband file (hg38:
  `https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz`) and centromeres are
  shaded red ("cen") and heterochromatin grey. Any `cytoBand*` file in the data folder is picked up.

- **Arc ends without CNV calls:** when no CN segments are loaded, each arc end sits on the
  coverage-derived CN beside its breakpoint (median of 5 bins), not on the baseline ploidy.
- **Coarse coverage:** if a window holds fewer than ~12 coverage bins (COLO829's files use 50 kb
  bins), a note says so: small CN changes can't be seen at that zoom.

## Comparing calls with a truth set
Give a "Comparison SV VCF" (e.g. the COLO829 truth set) and a **Truth set** tab appears below
the plot. It matches calls to truth junctions across the whole genome (or only the windows in view):
- A call matches when both ends are on the same chromosomes and each end is within the
  breakpoint tolerance (default 1 kb). SV type and end order are ignored, because callers label
  the same junction differently (DEL vs BND). Insertions match insertions. Each call and each
  truth event is used once, closest pairs first.
- Calls follow the sidebar filters (PASS, min support, SV types, min length); the truth set uses
  the same min length.
- The tab shows matched / not in truth / missed counts, precision and recall, and a table.
  For missed events, `offset_bp` is the distance to the nearest call on the same chromosomes
  (up to 1 Mb), so you can see when the tolerance is just too tight. Click a row to zoom there.
- "Not in truth" isn't always a false positive: truth sets miss low-VAF and complex events.

## Reading the plot
- Arcs attach to the CN of the flank each breakend keeps. A DEL arc jumps *over*
  the lost segment, a DUP arc sits *on* the gained segment, and a BND joins two windows.
- Junctions whose partner is outside every window show as a dotted stub labelled `→ chrX:pos`.
  Add that region as another window to see the arc.
- Several regions (one per line) are laid side by side on one axis, like gTrack's multi-window view.

## Getting real outputs without a big machine
wf-human-variation needs at least 16 CPUs / 32 GB RAM. Options:
1. **Public data:** EPI2ME's demo set (HG002 + mods, small) and the ONT Open Data
   datasets on AWS (`aws s3 ls --no-sign-request s3://ont-open-data/`).
2. **Run it on an HPC/cluster:** `-profile singularity`, then copy back only the small
   outputs (VCFs, regions.bed.gz, bedmethyl.gz). That's a few hundred MB, not the CRAM.
3. **Run a subset:** `--bed` restricts SNP/SV calling to target regions. Extracting one
   chromosome from a BAM first (`samtools view -b in.bam chr8`) makes a laptop run much lighter.

## Tests
`pytest -q` regenerates the synthetic data in a temp folder and checks the parsers, breakend
orientation, CN attachment of arcs, methylation column handling and gene selection.
