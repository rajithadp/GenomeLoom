# How to use GenomeLoom: a beginner's guide

Dec 13, 2026 · @rajitha perera

GenomeLoom is a web app that shows one stretch of a genome with copy number, structural variants, genes and DNA methylation stacked in a single plot. You run it on your own computer and open it in a browser. It reads the output files of the Oxford Nanopore pipelines `wf-human-variation` and `wf-somatic-variation`, and it does not run those pipelines itself.

## What you can do with it

- See where a structural variant (SV) joins two places in the genome, drawn as an arc over the copy-number level.
- See which genes a breakpoint falls in. Those genes turn red.
- See DNA methylation along the same region, separately for each of the two copies (haplotypes) of a chromosome.
- Compare your SV calls with a truth set and get precision and recall.

## What you need to know first

You do not need to program. You need to type a few commands in a terminal, and to know what a chromosome position such as `chr8:127,000,000` means. Every term is explained in the glossary at the end.

## Install it

GenomeLoom is a Python package, and installing it takes about five minutes. Use Python 3.10 or newer. Open a terminal and run:

```bash
python -m venv venv
source venv/bin/activate      # on Windows: venv\Scripts\activate
pip install "git+https://github.com/rajithadp/GenomeLoom.git"
pip install pysam             # optional, see below
```

Pysam makes region lookups in large methylation files fast, which you will want later. If you prefer conda, clone the repository, then run `conda env create -f environment.yml` and `conda activate genomeloom` inside the cloned folder. That environment also holds `htslib`, which provides the `tabix` command used later in this guide.

To check the installation, run `genomeloom --version`. It should print the version number.

## Try it on demo data

The repository can make a small fake dataset that has every kind of file: an amplicon, a deletion, a translocation and one haplotype with low methylation. It is only for learning the interface.

```bash
genomeloom-demo test_data SAMPLE
genomeloom
```

Your browser opens at `http://localhost:8501`. If it does not, copy that address into the browser yourself. Folder names in the sidebar are relative to the folder you ran `genomeloom` from, so start it from the folder that contains your data folders.

## Get real data

GenomeLoom reads a folder of pipeline outputs. Put all files for one sample in one folder, and the app finds them by name. The sample name before the first `.wf_` or `.wf-somatic` is called the alias.

| Track | File it looks for |
| --- | --- |
| SV arcs | `ALIAS.wf_sv.vcf.gz` (germline) or `ALIAS.wf-somatic-sv.vcf.gz` (somatic) |
| Copy-number segments | `ALIAS.wf_cnv.vcf.gz`, or any BED file with `chrom start end cn` |
| Coverage dots | `ALIAS.regions.bed.gz`, or `ALIAS_tumor.regions.bed.gz` and `ALIAS_normal.regions.bed.gz` |
| Methylation | `ALIAS.wf_mods.bedmethyl.gz`; `.1.` and `.2.` for haplotypes; `.ungrouped.` for reads without a haplotype |
| Somatic methylation | `ALIAS.wf-somatic-mod.tumor.bedmethyl.gz` and `...normal...` |
| Genes | any `*.gtf*` or `*.bed12*` in the folder, or a path you type in |
| Cytobands | any `cytoBand*` file in the folder, or a path you type in |

For genes, use the GENCODE basic annotation for human (release 50 was used for testing). For centromeres, use the UCSC `cytoBand.txt.gz` for hg38. Both are free downloads.

## Public data to practise on

Oxford Nanopore publishes outputs in the open bucket `ont-open-data`. You do not need an account. Use `curl -C - -O <url>`, which resumes a download that stopped.

- **COLO829 melanoma cell line, tumour with matched normal.** Folder `colo829_2024.03/wf_somatic_variation/sup/`. It has a small SV VCF (0.3 MB) and 50 kb coverage bins for tumour and normal. It has no methylation files. Use it for SV arcs, copy number and the truth-set comparison.
- **HG002, a healthy reference person.** Folder `giab_2025.01/analysis/wf-human-variation/sup/HG002/PAW70337/output/`. It has phased methylation files: `SAMPLE.wf_mods.1`, `.2` and `.ungrouped`, about 0.6 GB, 0.6 GB and 0.3 GB. Use it for methylation and haplotype differences.

Both folders also hold CRAM files of 80 to 100 GB. You do not need them to look at the outputs, so skip them.

If you can only run a small computer, you do not have to run the pipeline. Ask a colleague with a cluster to send you the small output files, or use the public ones above.

## Your first view

The sidebar on the left holds every setting. Work through it from the top.

1. **Data.** Leave Source on "Output folder". In "output folder", type the folder that holds your files, for example `test_data`. A "Sample (alias)" box appears. The grey line under it, "Found:", lists the tracks the app recognised, such as `sv, cnv, depth, meth`. If a track you expected is missing, the file name did not match the table in the previous section.
2. **Gene annotation and cytobands.** If a `.gtf` file or a `cytoBand` file is in the same folder, the app fills these boxes itself. Otherwise paste the file path into the box. The first time you load a gene file the app can need a minute or so to read it. After that it is remembered.
3. **Windows.** In the region box, type where to look as `chromosome:start-end`, for example `chr8:127,000,000-130,000,000`. Commas are optional, `chr8` and `8` mean the same thing, and `127e6` works too.
4. **Several windows at once.** Put one region on each line to place them side by side. This is how you see a translocation, where a piece of one chromosome is joined to another.

After a moment the plot appears. With the demo data and the default regions `chr8:122,000,000-134,000,000` and `chr14:104,500,000-106,500,000`, you see a high copy-number block on chr8, arcs between the two chromosomes, and red genes where a breakpoint falls inside them. The demo gene positions are made up, so do not read any biology into them.

Two settings are worth changing early. If the plot is crowded, lower "Max junctions drawn" under Junctions. If copy number goes very high in one place, switch "Y scale" under Copy number to "Square root", so levels 1 to 3 stay readable.

## Reading the plot

The plot has up to four panels, one above the other, all sharing the same horizontal position axis in megabases (Mb). A panel with nothing to show is left out.

| Panel | What you see | How to read it |
| --- | --- | --- |
| Copy number (top) | Grey dots, blue and grey bars, coloured arcs | Dots are the copy number estimated from read depth. Dark blue bars are copy-number segments from a caller. Pale grey bars are the baseline level where nothing was called. |
| Genes | Thick blocks and thin lines with arrows | Thick blocks are exons, thin lines are introns, the arrow is the strand. A gene in red contains a breakpoint. A gene in blue is one you asked to label. |
| Methylation | Lines from 0 to 100 | Percent of CpG sites methylated, one line per track. |
| HP1 − HP2 | Pink and cyan bars | Pink bars up where haplotype 1 is more methylated, cyan bars down where haplotype 2 is. Only shown when both haplotypes are on. |

## The arcs

An arc is one structural variant. Each end of the arc sits at the copy-number level of the piece of DNA that stays attached to that breakpoint.

- Red arc: deletion. It jumps over the lost segment.
- Blue arc: duplication. It sits on the gained segment.
- Orange arcs: inversion, shown as two arcs.
- Purple arc: a breakend that joins two places, usually on two chromosomes. You need both places in view to see the whole arc.
- Green triangle: insertion, drawn as a point.
- Dotted line with a triangle and a label such as "→ chr6:2,919,923": only one end is in view. Click it to show both ends.
- Grey dashed arc: an entry from the comparison set (a truth set).

Very short events would be a one-pixel spike on a wide view, so their arcs are widened. Hovering and the junction table still give the true positions.

Thin dotted vertical lines run down through the lower panels at each breakpoint. Use them to check whether a gene or the methylation changes at an SV.

## Shading

With a cytoband file loaded, the centromere is shaded red and labelled "cen", and heterochromatin is shaded grey. Reads cannot be mapped well there, so do not trust copy number or methylation in those stretches.

## One setting that matters a lot

Copy number here is estimated, not measured. It is the depth in each bin divided by the genome-wide median depth, times the "Baseline ploidy" you set. For a normal sample, leave it at 2. For a tumour, set it to the tumour's usual copy number. COLO829 looks right at 3, where chromosome 1 shows about 2 on the short arm and 4 on the long arm. If your normal regions sit at the wrong integer, change the ploidy first.

## Moving around

The quickest way to explore is to click what interests you. Hover first: every arc, gene, bar and dot shows a tooltip with its position and values.

- **Click an arc's dot, a gene label, a copy-number bar, a coverage dot or a methylation point** to zoom there. Clicking an SV opens both of its ends: one window if they are less than 3 Mb apart, otherwise two windows side by side. Clicking needs Streamlit 1.35 or newer, which GenomeLoom installs.
- **"Zoom to a junction or flagged gene"** is a drop-down above the plot. Pick an entry to jump to it. It also works if clicking does not.
- **Back, Zoom out and Reset** are the three buttons under the region box in the sidebar. Back returns to the previous view. Zoom out makes the view three times wider. Reset returns to the starting regions.
- **"Zoom padding around a click"** sets how much extra sequence a click includes. The default is 50,000 bp.
- **Type a region** in the box at any time. The plot updates when you click out of the box.

The small toolbar at the top right of the plot lets you drag to magnify, pan and reset the view. This only changes what you see in the plot. It does not change the region in the sidebar.

## Tables and saving

Under the plot are three counters and a set of tabs.

- **Junctions** lists every SV in view with its type, both ends, the genes at each end, and its read support. A button saves it as a TSV file.
- **CN segments** lists the copy-number segments.
- **Files** shows which file each track was read from. Check it when a track is missing.

To keep a figure, use the camera icon in the plot toolbar to save an SVG, or "Download this view as interactive HTML" for a page that keeps the hover tooltips.

## Methylation

DNA methylation is a chemical mark on cytosines in CpG sites. Nanopore reads carry it, and the tool `modkit` turns it into a bedMethyl file, which lists, for every CpG, how many reads cover it and what percent are methylated. GenomeLoom averages the CpGs into bins and draws one line per track.

### The tracks

| Track | What it contains |
| --- | --- |
| HP1 and HP2 | Reads assigned to haplotype 1 or 2, the two copies of a chromosome |
| Unphased | Reads the pipeline could not assign to a haplotype |
| Aggregate | All reads together, when the pipeline writes one |
| Tumour and Normal | Somatic runs, one file for each |

HP1 and HP2 are just labels from the phasing. They do not say which parent a copy came from. A stretch with no heterozygous variants cannot be phased, so HP1 and HP2 are empty there. Add the Unphased or Aggregate track to see it.

### Settings under "Methylation"

- **Tracks.** Pick which lines to draw.
- **Modification.** 5mC is the usual methylation. 5hmC is a related mark.
- **Min valid coverage per CpG.** CpGs covered by fewer reads are dropped. The default is 5. Lower it to 2 if a line looks sparse.
- **Methylation points per view.** How many bins to draw. Use about 150 to 400 for a window of 100 kb or less, because too many bins on few CpGs make a noisy line. The default of 1000 suits a view of several megabases.
- **HP1 − HP2 axis.** The default is plus or minus 30 points. Raise it to 100 if the bars run off the top.

### What the HP1 − HP2 track is for

Most of the genome shows small, noisy differences between haplotypes. A real allele-specific region shows as a block of bars on one side, tens of points tall. The best-known examples are imprinting control regions. In the public HG002 data, the start of KCNQ1OT1 (chr11, about 2.6985 to 2.701 Mb in hg38) is about 95% methylated on haplotype 1 and about 0% on haplotype 2, and the track shows a block at plus 90 or more. COLO829 cannot show this around H19, because that stretch has no phase in it.

### Speed with big files

A whole-genome bedMethyl file is about 600 MB. Without an index, the app reads the whole file every time you choose a new region, which took 5 to 10 minutes in testing. With an index, it reads only your window and takes seconds. Make the index once for each file:

```bash
tabix -p bed SAMPLE.wf_mods.1.bedmethyl.gz
```

This needs `tabix` and the Python package `pysam`, both available with pip (`pysam`) or conda (`htslib`, `pysam`). If `tabix` says the file is not BGZF, convert it first: `zcat f.gz | bgzip > tmp.gz && mv tmp.gz f.gz`.

### No methylation files? Make them from a CRAM

If you only have an aligned CRAM or BAM with methylation tags, you can make bedMethyl for one region. This example takes 7 Mb of the public COLO829 tumour CRAM, and any CRAM works the same way. You need `samtools` and `modkit`.

```bash
export REF_PATH="https://ont-open-data.s3.amazonaws.com/colo829_2024.03/wf_somatic_variation/sup/ref_cache/%2s/%2s/%s"
samtools view -b https://ont-open-data.s3.amazonaws.com/colo829_2024.03/wf_somatic_variation/sup/COLO829_tumor.ht.cram \
  chr8:125000000-132000000 -o tumor.bam && samtools index tumor.bam
samtools faidx <reference.fasta> chr8 > chr8.fa && samtools faidx chr8.fa

samtools view -b -d HP:1 tumor.bam -o hp1.bam && samtools index hp1.bam
samtools view -b -d HP:2 tumor.bam -o hp2.bam && samtools index hp2.bam
for s in tumor hp1 hp2; do
  modkit pileup $s.bam $s.bed --ref chr8.fa --cpg --combine-strands \
    --modified-bases 5mC 5hmC --region chr8:125000000-132000000
done
gzip -c tumor.bed > SAMPLE.wf_mods.bedmethyl.gz
gzip -c hp1.bed   > SAMPLE.wf_mods.1.bedmethyl.gz
gzip -c hp2.bed   > SAMPLE.wf_mods.2.bedmethyl.gz
```

Option names differ between modkit versions. This was tested with modkit 0.6.4 and samtools 1.25. If modkit rejects an option, run `modkit pileup --help`.

## Checking calls against a truth set

A truth set is a list of structural variants that people have confirmed for a sample. Comparing your calls with it tells you how many real events the caller found and how many of its calls are extra.

In the sidebar, paste the path of a truth VCF into "Comparison SV VCF". It must use the same genome build as your data, hg38 for the examples here. Two things appear:

- Grey dashed arcs in the plot, one for each truth junction in view.
- A **Truth set** tab under the plot, which works on the whole genome, not just the view.

### How a call is matched

A call matches a truth event when both of its ends lie on the same chromosomes and each end is within the breakpoint tolerance of the truth event's ends. The default tolerance is 1,000 bp. SV type and the order of the ends are ignored, because callers label the same event differently, for example as a deletion in one file and as a pair of breakends in another. Each call and each truth event is used once, and the closest pairs are matched first.

The calls follow your sidebar filters: PASS only, minimum supporting reads, SV types and minimum length. A change there changes the counts.

### The numbers

| Count | Meaning |
| --- | --- |
| Matched | Calls that found a truth event |
| Not in truth | Calls with no truth event nearby. Not always wrong, since truth sets miss low-frequency and complex events. |
| Missed | Truth events no call was near |
| Precision | Matched divided by all calls |
| Recall | Matched divided by all truth events |

The table lists missed events first, then calls not in the truth set, then matched calls. Click a row to zoom to it. For a missed event, the `offset_bp` column gives the distance to the nearest call on the same chromosomes. A value just above the tolerance means the call is there and the tolerance is too tight. An empty value means no call lies within 1 Mb.

### A worked example

On COLO829 with PASS only and at least 5 supporting reads, 41 calls matched, 12 were not in the truth set and 12 events were missed, giving 77% precision and 77% recall. Unticking PASS only and lowering the minimum to 2 did not change the 12 missed events, but raised the calls not in the truth set to 43 and lowered precision to 49%. The missed events had no offset, and a search of the raw VCF at two of them found no records, so the caller most likely never made those calls.

## When something looks wrong

| What you see | Likely cause | What to do |
| --- | --- | --- |
| "No wf-human-variation / wf-somatic-variation outputs in that folder" | The app was started from another folder, or the files are named differently | Stop the app, `cd` to the folder that contains your data folder, start it again, and check the names against the table in "Get real data" |
| `ModuleNotFoundError` when starting | The environment you installed GenomeLoom into is not active | Activate it (`source venv/bin/activate` or `conda activate genomeloom`) |
| A track you expected is missing | Its file name was not recognised | Read the "Found:" line in the sidebar and the Files tab under the plot |
| Normal regions sit at the wrong copy number | Baseline ploidy is wrong for this sample | Change "Baseline ploidy" under Copy number, for example to 3 for COLO829 |
| Few coverage dots, and a note about 50 kb bins | The depth file has coarse bins, so a small window holds very few | Zoom out, or make finer depth bins with `mosdepth --by 1000` |
| Clicking the plot does nothing | Streamlit is older than 1.35 | Update it, or use the "Zoom to" drop-down above the plot |
| Methylation lines stop, or HP1 and HP2 are empty over a stretch | Reads there have no haplotype tag | Add the Unphased or Aggregate track |
| Methylation line is very jagged | Too many bins for the number of CpGs | Lower "Methylation points per view" to 150 to 400, or lower the minimum coverage |
| The first load of a methylation file takes minutes | The file has no index | Run `tabix -p bed file.gz` once |
| A whole chromosome shows few genes | More than 300 genes are in view, so the app shows only flagged genes and a gene-density strip | Zoom in, or raise "Density mode above" |
| Too many arcs to read | Many calls pass the filters | Raise "Min supporting reads", or lower "Max junctions drawn" |
| A setting you changed in the code has no effect | The app is still running the old code | Press Ctrl+C in the terminal and start `genomeloom` again. Reloading the browser is not enough. |
| A truth set matches nothing | Wrong genome build, or tolerance too small | Check that both files use hg38 and raise the tolerance |

If none of this helps, the Files tab shows exactly which files were read, which is the first thing to send when you ask for help.

## Glossary

| Term | Meaning |
| --- | --- |
| Alias | The sample name at the start of the pipeline's file names |
| Baseline ploidy | The copy number of normal regions in this sample, 2 for a healthy person |
| bedMethyl | A table of CpG sites with read counts and percent methylated, made by modkit |
| Breakend (BND) | One end of a structural variant, written in a VCF as a position and a partner position |
| Breakpoint | The place where DNA is cut and rejoined in a structural variant |
| Copy number (CN) | How many copies of a stretch of DNA a cell carries |
| CpG | A cytosine followed by a guanine, the sites where methylation is measured |
| CRAM and BAM | Files of aligned reads. A CRAM is the smaller, compressed form. |
| Coverage or depth | How many reads cover a position |
| Haplotype | One of the two copies of a chromosome. Phasing is assigning reads to a haplotype. |
| hg38 | Version 38 of the human reference genome, used for all positions here |
| Imprinting | A gene whose copy from one parent is switched off by methylation |
| Junction | One structural variant, drawn as an arc |
| Precision and recall | How many calls are right, and how many true events were found |
| Structural variant (SV) | A rearrangement of 50 bp or more: deletion, duplication, inversion, insertion or translocation |
| tabix | A tool that indexes a sorted file so a region can be read without reading the whole file |
| Truth set | A list of structural variants that have been confirmed for a sample |
| VCF | The standard text file for variant calls |
| Window | The region of the genome shown in the plot. Several windows can be shown side by side. |
| 5mC and 5hmC | Two chemical forms of methylated cytosine |
