# GenomeLoom technical reference

For installation and first use, start with the [main README](../README.md).
This reference preserves the previous detailed README, including the original
Genome viewer instructions, experimental reconstruction methods, input formats,
validation commands and research limitations. Commands that refer to files in the
repository are intended to be run from its root directory.

The guided Decoil workflow is separate from the independent GenomeLoom engine.
Neither reconstructing a circular candidate nor matching an external reconstruction
establishes physical ecDNA localisation. The automatic engine remains experimental.

---

**An interactive, multi-omic genomic viewer for Oxford Nanopore `wf-human-variation` and `wf-somatic-variation` outputs.**

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue)](https://www.python.org/)
[![Streamlit](https://img.shields.io/badge/Streamlit-1.35%2B-FF4B4B)](https://streamlit.io/)

GenomeLoom visualizes copy number as segments on a y-axis, with SV junctions drawn as arcs between breakpoints. It integrates haplotype-resolved methylation, gene annotations, and truth-set benchmarking into a single, interactive web interface.

> 📖 **New to GenomeLoom?** Read the **[Beginner's User Guide](USER_GUIDE.md)** for a step-by-step walkthrough, public datasets to practice on, and troubleshooting tips.

![GenomeLoom Overview](overview.png)

## 📖 Table of Contents

- [Key Features](#-key-features)
- [Quick Start](#-quick-start)
- [Beginner's User Guide](USER_GUIDE.md)
- [Data Inputs](#-data-inputs)
- [Navigating the Plot](#-navigating-the-plot)
- [Advanced Features](#-advanced-features)
  - [Somatic (Tumour/Normal) Data](#somatic-tumournormal-data)
  - [Whole-Chromosome Views](#whole-chromosome-views)
  - [Truth Set Benchmarking](#truth-set-benchmarking)
  - [Imprinting Example (HG002)](#imprinting-example-hg002)
- [Getting Real Outputs](#-getting-real-outputs)
- [Testing](#-testing)
- [Citation](#-citation)
- [License](#-license)

---

## ✨ Key Features

- **Multi-Window View:** Display multiple genomic regions side-by-side to visualize inter-chromosomal translocations (like gTrack/JaBbA).
- **Multi-Omic Integration:** View Copy Number Variations (CNV), Structural Variants (SV), Gene Annotations, and Methylation in one synchronized view.
- **Somatic & Germline Support:** Fully compatible with both `wf-human-variation` (Sniffles2, Spectre) and `wf-somatic-variation` (Severus, nanomonsv) pipelines.
- **Truth Set Benchmarking:** Upload a truth VCF to instantly calculate precision/recall and visually audit false negatives/positives.
- **Intelligent Scaling:** Automatically switches to gene-density histograms and highlights centromeres when zooming out to whole-chromosome views.

### Haplotype-Resolved Methylation
Real ONT data (COLO829 tumour, 7 Mb around MYC): copy number, genes and phased 5mC in one view. HP1 and HP2 are drawn as separate tracks, here showing large hypomethylated domains and promoter dips that both haplotypes share.
![GenomeLoom methylation](colo829_methylation.png)

When both HP1 and HP2 are selected, a thin **HP1 − HP2** track appears under the methylation panel: pink bars up where HP1 is more methylated, cyan bars down where HP2 is, so allele-specific regions stand out. Bins with fewer than 2 CpGs in either haplotype are left out; switch it off under Methylation in the sidebar.

### Multi-Window Translocation View
See how structural variants connect different chromosomes while retaining full gene and copy-number context.
![GenomeLoom Multi-Window](multi_window.png)

---

## 🚀 Quick Start

GenomeLoom is a Python package (3.10 or newer). Install it into a virtual environment or a conda environment.

**With pip (Recommended):**

```bash
python -m venv venv
source venv/bin/activate  # On Windows: venv\Scripts\activate

# Install the package from PyPI
pip install genomeloom

# Optional: Install pysam for fast lookups in tabix-indexed bedMethyl files
pip install pysam
```

**For Development (Conda)** (Clone the repository first. This installs GenomeLoom in editable mode, so code edits take effect immediately):

```bash
git clone https://github.com/rajithadp/GenomeLoom.git
cd GenomeLoom
conda env create -f environment.yml
conda activate genomeloom
```

**Generate synthetic test data and start the app:**

```bash
# Generates fake outputs: amplicon, deletion, translocation, HP1-only hypomethylation
genomeloom-demo test_data SAMPLE

# Launch the app
genomeloom
```

The app opens in your browser. Folder names you type in the sidebar are relative to the folder you started genomeloom from, so start it from the folder that contains your data (here, the one that contains test_data). Options are passed on to Streamlit, for example genomeloom --server.port 8502.

**Next step:** Once you have the demo data running, check out the **[Beginner's User Guide](USER_GUIDE.md)** to learn how to load your own data, generate bedMethyl files from a CRAM, and navigate the interface.

---

## Guided ecDNA analysis (experimental)

GenomeLoom has three separate workspaces:

- **Genome viewer**: the original interactive CN/SV/methylation browser.
- **ecDNA analysis**: a direct local aligned-read-to-candidate workflow.
- **Amplicon Explorer**: inspect, annotate and compare external reconstructions
  and their evidence without running a caller.

For the optional external Decoil workflow, use a coordinate-sorted Oxford Nanopore whole-genome BAM
with its adjacent BAI, a matching uncompressed reference FASTA with its FAI,
and an existing separate Conda environment containing **Decoil 2.0.2** and
its upstream dependencies. Follow the [Decoil installation instructions](https://github.com/madagiurgiu25/decoil-pre)
and check the installed CLI with `decoil-pipeline sv-reconstruct --help`.
GenomeLoom checks the pinned package version and required CLI options before
starting; it does not install dependencies or download references.
The [upstream pipeline](https://github.com/madagiurgiu25/decoil-pre/blob/main/docs/decoil_pipeline_modes.md)
performs structural-variant calling, coverage processing and reconstruction.

Launch from your own local Linux/WSL terminal (not a shared or publicly
accessible server):

```bash
conda activate genomeloom
GENOMELOOM_ENABLE_ANALYSIS=1 genomeloom --server.address 127.0.0.1
```

Select **ecDNA analysis** in the sidebar and choose **New analysis (Decoil)**:

1. Enter a sample ID, local BAM path, declared assembly, matching FASTA and
   output folder. Optionally select the existing Conda environment name
   (default `envdecoil`), thread count and uncompressed gene GTF.
2. Confirm sample/platform/reference compatibility and select **Check inputs
   and engine**. This checks indexed access, BAM header/reference contig names
   and lengths, file stamps, the engine and detected disk space. It does not
   prove specimen identity, sequencing platform or reference sequence identity.
3. Select **Run ecDNA analysis** to launch the checked input snapshot in a
   detached local worker, with the caller's default parameters and
   `--skip` (omit generated sequence FASTAs). Inputs are staged as symbolic
   links rather than copied. Do not edit the source files during processing.
4. Refresh the run status and log, or request a cooperative stop. Reopen
   the run folder from **Open previous run**. Each run retains its own
   manifest, command arguments, worker/engine logs, temporary directory and
   caller outputs.
5. On successful exit and import of one readable native
   `reconstruct.ecDNA.filtered.bed`, explore the reported candidate circles,
   including their ordered fragments and native estimated proportions. View
   them in a linear or circular layout, and export JSON and TSV. The sibling
   summary, when supplied, is retained exactly. Output checksums are verified
   on reopening. Original coordinate origin remains unresolved.

**Example results** uses an explicitly invented native fixture, without
executing the engine. A missing, ambiguous or malformed result is distinct
from a valid header-only result with zero reported candidates. Neither is
proof of ecDNA absence. In this external Decoil route, GenomeLoom does not independently reconstruct
or classify ecDNA, verify physical localisation, or certify analysis accuracy.
The guided workflow is not yet a FASTQ alignment workflow.

Disk preflight requires at least 15 GiB detected free space and the worker
requests a stop if detected free space drops below 5 GiB. WSL checks include
the mounted Windows C: drive when detected. These are minimum reserves,
not an estimate of BAM-dependent intermediate storage or a guarantee against
disk exhaustion. The app does not delete inputs or incomplete outputs. Large
BAM uploads are deliberately avoided; use local paths. The actual engine
installation and real-specimen end-to-end run must be validated separately
from the invented subprocess and indexed-BAM regression fixtures.

---

## GenomeLoom independent reconstruction prototype

In the **ecDNA analysis** workspace, select **GenomeLoom reconstruction**. This
experimental engine accepts a **prepared oriented breakpoint graph** or constructs
a bounded regional graph directly from an indexed ONT BAM. Neither route uses
external cycles. The invented example runs without any external caller or
downloads. Select **Generate circular candidates**, inspect exact
ordered fragments in a circular or linear layout and export the complete
candidate report.

### Graph format and method

Download the example JSON from the prototype UI. Schema version 1 requires
`sample`, `assembly` (GRCh37, GRCh38 or Synthetic), explicit
`coordinate_system: "0-based half-open"`, nonoverlapping `segments`
(each with ID, chromosome, start0/end0), and physical `junctions` (ID,
two segment ports `L` or `R`, and `kind: "reference"` or `"variant"`).
Here L/R identify the lower/upper segment boundary, not the retained reference
side convention in the existing BAM evidence scanner. Optional per-segment
and per-junction `capacity` values are user-declared model dosage capacities,
not automatically calibrated copy numbers. Optional `chains` contain ID,
ordered signed segment IDs and exact connecting junction IDs.

The engine independently enumerates bounded closed oriented traversals with
at least one declared variant junction. It permits nonperiodic repeated
fragments, canonicalizes rotation and whole-traversal reverse complement,
and excludes exact repetitions of an entire primitive cycle. It preserves
different orderings even when their segment/junction multiplicities are the
same. Exact supplied chain compatibility allows closure wrap and reverse
direction; compatible chain records are not independently validated reads.
Optional capacities yield only a necessary per-candidate upper bound from
known input terms (minimum capacity divided by occurrence count). There is
no joint abundance fit, graph balancing, likelihood score or classification.
The report includes the original graph, exact geometry, bounds, candidate
inventory, chain assignments and source hashes. Candidate IDs are graph-local
identifiers, not cross-graph equivalence or biological identities. A search stopped at an
expansion or candidate cap is explicitly incomplete. Even complete searches
are only complete within the declared length/repeat bounds.

This is an original implementation of a deliberately small, inspectable
prototype rather than a claim of a novel graph-theoretic algorithm. Prior
related approaches include
[AmpliconArchitect](https://doi.org/10.1038/s41467-018-08200-y),
[CoRAL](https://pmc.ncbi.nlm.nih.gov/articles/PMC10888815.1/),
[Decoil](https://genome.cshlp.org/content/34/9/1355), and
[JaBbA](https://doi.org/10.1016/j.cell.2020.08.006).
No comparison to their reconstruction accuracy has been established.
Whole-genome breakpoint evidence discovery, calibrated dosage, more complete
long-read phasing, mixture fitting and independent real-sample benchmarking
remain future work. The automatic autosomal depth-seed prototype below provides
bounded region selection, not genome-wide structural reconstruction.

### Automatic analysis from indexed ONT BAM (experimental)

Start locally with `GENOMELOOM_ENABLE_ANALYSIS=1 genomeloom --server.address 127.0.0.1`
(never enable local file access on a shared server). Open **ecDNA analysis →
Automatic analysis (GenomeLoom)**, declare sample and assembly, provide the
local coordinate-sorted BAM with its adjacent BAI, confirm source pairing, and
select **Discover and reconstruct candidates**. No FASTQ alignment, external
ecDNA caller, or manually entered region is required for this workflow.
The local session scans by chromosome and should stay open until completion.
The original manual BAM, prepared graph, external Decoil and Genome viewer
workspaces are retained separately.

The pilot uses `pysam`'s bundled `samtools bedcov` primitive on 100 kb windows
across the 22 named autosomes, counting primary alignments at MAPQ ≥20 and
excluding unmapped, secondary, supplementary, duplicate and QC-failed records,
deletions and reference skips. This depth primitive does not specially exclude
MAPQ 255; stricter graph read filters are unchanged. The threshold is the
maximum of 3× observed depth and 5× the median complete-window depth; adjacent
qualifying windows merge into seeds ≥200 kb. Zero baseline means fold is
unavailable. The depth-ranked seeds receive 100 kb clipped flanks. Whole padded
seeds are accepted greedily within 8 merged regions and 5 Mb total; touching
or overlapping padded regions merge. All seed decisions and omitted seeds are
retained. A seed can be partly covered by another selected region; a selection
status is not a biological assignment. The existing bounded graph engine
receives only selected regions, never an inferred architecture from an external
caller. If graph construction fails, the completed discovery report remains
available without a partial graph. The default thresholds are explicitly
experimental, not optimized or calibrated. Sex chromosomes and noncanonical
contigs, unselected regions, GC/mappability, tumor purity/ploidy, linear
alternatives and physical localisation are not assessed by this prototype.
A complete reference dictionary and a user attestation do not establish
whole-genome coverage or sample identity. Missing seeds or circles do not
establish ecDNA absence.

The saved COLO320DM validation bundle replays the original 28,823 depth windows,
seven ranked seeds, the 4.5 Mb selected plan, and both saved graph architectures
without a BAM. No real data are bundled in the source repository. Use:

```bash
python -m validation.validate_automatic_discovery \
  --bundle /path/to/GenomeLoom_COLO320DM_automatic_validation.zip \
  --out /path/to/new_validation_directory
```

With the original GRCh37 BAM and BAI, add `--bam /path/to/COLO320DM_hg19.bam
--confirm-bam` to perform the independent live depth scan and bounded graph
replay. A difference in coverage or architecture fails the exact comparison;
inspect alignment and samtools versions rather than changing thresholds to
force a match. Saved-data and live replay checks do not prove physical ecDNA
or comparative reconstruction accuracy. The app allows complete discovery and
candidate JSON downloads, with depth and evidence data retained separately
from display settings. File stamps and header hashes track input snapshots,
not full-file checksums or biological pairing.

### Regional BAM reconstruction (experimental)

Run the app locally, with explicit opt-in (never enable on a shared server):

```bash
GENOMELOOM_ENABLE_ANALYSIS=1 genomeloom --server.address 127.0.0.1
```

Open **ecDNA analysis → GenomeLoom reconstruction → Build from indexed BAM**.
Enter a local coordinate-sorted unpaired ONT genomic BAM with a neighboring
`.bam.bai` or `.bai` index, sample identifier, assembly, and one
`chromosome:start0-end0` region per line (0-based half-open). Confirm the
sample/reference and click **Build graph and generate candidates**. No
AmpliconArchitect, CoRAL or Decoil reconstruction is invoked. No large input
is copied or uploaded; no temporary BAM or index is created.

The independent graph builder uses bounded indexed fetches (up to 8
disjoint non-touching regions, 5 Mb combined, 100,000 fetched records).
It checks exact contig bounds; reference sequence identity and sample pairing
remain user-declared. It counts distinct read-group/query-name keys supporting
exact oriented variant joins from reciprocal SA geometry **and actual primary
and supplementary records**, with consistent original query length, ordered
nonoverlapping query spans and bounded gap. Incomplete chains, ambiguous
alignments, unavailable MAPQ, unsupported CIGARs and low-quality or excluded
records are not used to invent links. It partitions declared windows at
supported exact variant boundaries. Reference edges require an actual
contiguous matched-base block across a boundary with configurable anchors.
Ordered constraints retain exact accepted split links and the intervening
reference adjacency only when the actual middle alignment spans it. Distinct
constraint records and their separate supporting read-key counts are reported.
Matched alignment depth is clipped per fragment and is not calibrated copy
number or a molecule count. No capacities are inferred. Graph and report
exports retain the evidence settings, diagnostics, coordinate declarations,
source file stamps and header hash (not a whole BAM checksum).

The conservative exact rule can miss real joins, especially when SA spans differ
from detailed-record geometry, breakpoints jitter, repeat alignments compete or
partner records fall outside the specified regions. There is no breakpoint
clustering, insertion sequence reconstruction, genome-wide seed detection,
read realignment, quantitative confidence, fitted abundance or physical ecDNA
classification. A graph may contain plausible alternatives or no candidates;
neither establishes physical ecDNA presence or absence. The graph and circular
candidate reports are exploratory research outputs.

Validate on a tiny **invented** indexed BAM before attempting real regions:

```bash
python -m validation.validate_bam_reconstruction --out ~/genomeloom_validation/bam_reconstruction_v1
```

This new directory includes an invented BAM, its index, the generated report
and validation CSV. The validator compares the read-record model and actual
indexed BAM output, hand-specified oriented junction support, exact reference
tiles, chain constraints, depth and candidates against a separate exhaustive
tiny-graph oracle. In environments missing pysam, `--records-only` checks
only the in-memory detailed-record model; it does not validate BAM I/O.
To reproduce the invented result in the UI, use sample `Invented`, assembly
`Synthetic`, the generated `invented_evidence.bam`, regions
`chr8:1000-1200` and `chr11:2000-2100` on separate lines, 4 maximum fragment
occurrences and 2 maximum occurrences per segment. Expect 3 candidates
within these bounds (100, 300 and 400 bp).

### Validation without downloading sequencing data

```bash
python -m validation.validate_genomeloom_reconstruction --out ~/genomeloom_validation/independent_reconstruction_v1
```

The output directory must be new. Validation includes a hand-defined graph with
known candidate traversals, reverse-complement/inventory invariance and
independent exhaustive enumeration on tiny invented graphs. It confirms
algorithmic behavior only, not reconstruction accuracy on cancer samples or
physical ecDNA. Candidate absence does not establish ecDNA absence.

---

## Experimental Amplicon Explorer

Plots in ecDNA analysis and Amplicon Explorer share the original Genome viewer
color family: navy copy number, vivid chromosome colors, purple genes, orange
regulatory intervals, green classifier intervals and distinct evidence-status
colors and symbols. The same chromosome keeps its color across selections
and linear/circular views; nonstandard contig colors are deterministic. Colors
are presentation only, not biological labels or classification evidence.

Select **Amplicon Explorer** in the sidebar workspace selector. The Genome
viewer remains a separate workspace. Choose a sidebar **Section**, then the
**Inspect** view:

| Section | Views |
| --- | --- |
| Explore | Reconstructed paths, Dashboard, Integrated visualisation, Path annotations, Breakpoint graph |
| Evidence | Graph-to-path consistency, Copy-number flow, Breakpoint read evidence, Classifier features |
| Native & compare | Native reconstructions, Architecture comparison, Cross-caller amplicon matching |
| Report | Integrated report |

The last view per section is remembered for the session, including after
visiting the Genome viewer. Native reconstructions and cross-caller amplicon
matching use their own inputs, without showing the shared AA project loader;
returning to a project-based view restores the selected project path.
Project loading still confirms pairing and opens Dashboard. No coordinate,
abundance, evidence or report calculation is changed by navigation.

In **Explore → Reconstructed paths**, start with the synthetic demonstration
or load a CoRAL/AmpliconArchitect cycles text file using the uploader or a local
path. Inspect reported circular and linear paths, fragment orientation and
order, length, path copy count, and optional source metadata; export an ordered
TSV. No SV or CN input is required for this view. The circular diagram uses
exact proportional angular widths with thin boundaries; compact occurrence
number/orientation labels reduce clutter, and hover and fragment tables retain
the full identifiers. The topology camera button exports an SVG in supported
browsers. Dashboard and Native reconstructions use the same presentation
settings; the original Genome viewer plots are unchanged.

- See the [CoRAL output format](https://github.com/AmpliconSuite/CoRAL) and
  [AmpliconArchitect cycles format](https://github.com/virajbdeshpande/AmpliconArchitect).
- Source coordinates are preserved; lengths count inclusive first/last bases and
  repeated segments. Choose the source reference assembly; no assembly is inferred.
- CoRAL cycle files may mix explicit `Path=` linear records and `Cycle=`
  records. Both record labels are preserved; explicit `Path=` records must
  have valid linear source/sink markers. Duplicate IDs across either label
  and conflicting identifier fields are rejected, not silently merged.
- Legacy AA linear paths with a single adjacent 0-/0+ pair in cyclic token
  order are normalized to start at 0+ and end at 0-. Fragment orientation and
  multiplicity are preserved; original tokens and normalization status are
  included in the exported TSV. Other marker patterns are rejected.
- Recognizable interval-only files, with or without the segment-list header,
  are displayed as no reported paths, not as evidence of ecDNA absence or
  successful reconstruction.
- The caller's reported cycles are **not independently validated ecDNA calls**.
  Circular paths can also arise in chromosomal amplification architectures.
  Sequence realignment, ecDNA classification, automatic VCF-to-junction
  import for the read-evidence view remain follow-up work. Decoil-specific
  viewing is available in **Native & compare → Native reconstructions**.
- Select **Breakpoint graph** to load an AA graph file even without a cycles
  file. Explore caller-reported sequence and junction edges, filter by type
  or chromosome, and export every edge with original source fields. The
  bounded schematic graph uses vertex order, not physical distance. Reported
  sizes and read-pair metadata are preserved, including decimal support and
  distinct empty versus unavailable homology fields. No read-level validation
  or ecDNA classification is performed.

- Select **Graph-to-path consistency** to compare paired AA cycles and graph
  files from the same amplicon. The check maps each fragment to one exact
  sequence edge or a contiguous, unambiguous tiling; verifies oriented
  junctions within and between fragments, circular closure, and source
  connections at both linear ends; and retains all matching edge candidates.
  Export path summaries and selected path-level evidence tables. The check
  uses source coordinates verbatim and cannot confirm copy-number flow,
  raw read support, or biological ecDNA localization. A discrepancy should
  trigger review of inputs and conventions, not automatic rejection.

- Select **Copy-number flow** for paired AA input to sum reported path copy
  counts over all traversals (including repeated and tiled fragments), and
  compare them to reported graph capacities. Parallel breakpoint candidates
  are pooled by oriented adjacency or internal source vertex; no allocation
  to a particular parallel edge is assumed. The view reports residual and
  over-allocated groups, length-weighted bounded sequence capacity coverage,
  and internal vertex incidence balance (self-loops count twice). Strict
  tolerance is max(1e-6 CN, 1e-6 × the maximum absolute quantity), and review
  tolerance is max(0.01 CN, 1% × the maximum absolute quantity). These
  are numerical review thresholds, not biological tests. Pathless inputs
  have no path-allocation interpretation; incomplete structural mappings
  stop the quantitative audit. Negative copy counts are flagged.
  Export the summary, all capacity groups and vertex balances as TSV.
  Residuals, over-allocation and balance neither establish reconstruction
  completeness nor independently verify reads, breakpoints or ecDNA.

- Select **Path annotations**, then select a reported path and provide
  a GTF (gene rows only) and/or BED3+ interval file (plain text or gzip).
  Confirm an identical declared GRCh37/GRCh38 reference and the cycles
  coordinate origin (0-based or 1-based inclusive). GTF and BED intervals
  become 0-based half-open; chromosome names must match exactly. No
  liftover, build detection or aliases are assumed. The linearized
  path view clips features to each fragment occurrence and flips strand
  on reversed fragments; repeated segments retain separate occurrences.
  Input records remain separate even with identical names. Unique
  reference coverage unions overlaps; projected occurrence length counts
  repeats. Full reference coverage does not demonstrate gene integrity,
  regulatory activity, or physical ecDNA. BED12 blocks and extra BED
  fields are not interpreted. TSV exports preserve source/coordinate
  provenance. Cyclic paths are displayed from the caller-reported
  starting point, with closure at the two ends.

- Select **Breakpoint read evidence** to inspect a manually entered oriented
  junction in a local, indexed long-read BAM. Declare and confirm the sample
  and assembly; contig names must match the BAM header exactly. Coordinates
  are 1-based included reference bases adjacent to the junction, and L/R
  denotes the left/right reference endpoint (not the strand of the read).
  Fetch both bounded windows, exclude paired, secondary, duplicate and
  QC-failed records and unavailable MAPQ, and compare direct SA-tag links
  using original-read query coordinates (including hard/soft clipping and
  reverse-strand transformation). Both alignments must meet the chosen
  MAPQ, aligned-base, endpoint and query-gap/overlap thresholds. Unsupported
  CIGARs and unequal implied full query lengths are excluded. SA summaries
  may contain net terminal insertion/deletion operations (as in minimap2);
  these are parsed as reported span boundaries rather than literal edits.
  When an eligible detailed partner record with identical reference and
  query geometry is present, its own CIGAR is used for the evidence and
  raw SA CIGAR text is retained. SA-only geometry remains explicitly approximate.
  Deduplicate candidate links by read group and read name; retain one best
  link per key and mark ambiguity in endpoint assignment. The output
  distinguishes SA-link-only evidence from a matching eligible partner
  alignment geometry also observed in the scanned windows. Export candidate
  read TSV and full scan JSON with settings and window diagnostics.
  No raw sequence realignment, automatic name aliasing, CRAM support,
  VCF import or paired-end inspection is provided in this first version.
  Window counts are alignment counts, not depth or independent read counts;
  low or absent coverage, missing tags, CIGAR limitations or filters can
  prevent detection. No allele-frequency estimate, variant call, inferred
  full amplicon path, or physical ecDNA identification is made. Read-level
  evidence depends on the existing aligner's reported alignments.
  See the [SAM and SAM tags specifications](https://samtools.github.io/hts-specs/).

  After a successful scan, **Inspect candidate read** selects a deduplicated
  read group/name pair from the candidate table. The two retained alignment
  spans appear on separate lanes along the original unclipped query (0-based,
  half-open). Colour and strand labels distinguish forward/reverse reference
  orientation; hatching marks approximate SA-only geometry. The query gap,
  overlap, or zero-width join is highlighted, with whole-read and junction
  zoom views. Hover and the detail table show reference coordinates (1-based,
  inclusive), query coordinates, MAPQ, matched anchor side, and signed
  endpoint deviations. The selected CIGARs and original partner SA summary
  are available separately; download JSON preserves the selected read, scan
  settings, and graph/path provenance when applicable. This is a view of
  the scanner's retained pair, not all alignments for that read, primary/
  supplementary flag assignment, base-level alignment, or an inferred
  complete circular molecule. Blank query intervals are not necessarily
  unaligned.

- In **Breakpoint graph**, filter the graph and enable **Inspect a reported
  discordant junction in BAM**. Alternatively, in **Graph-to-path
  consistency**, select a path and enable the same option below its
  junction checks to inspect a matched between-fragment or circular-closure
  occurrence. Select a graph line (and path occurrence, if applicable).
  Only discordant internal edges with distinct oriented endpoints are
  selectable; concordant/source/identical-endpoint edges are excluded.
  Choose the graph's coordinate origin explicitly from caller provenance
  (0-based inclusive or 1-based inclusive); minus maps to L and plus to R,
  and 0-based positions are incremented by one. No origin is inferred from
  reported size. Transferred endpoints are read-only; exact contig names
  and bounds are checked by the existing indexed BAM scanner. Graph and
  BAM sample and GRCh37/GRCh38 assembly declarations must match before a
  scan; these are user attestations, not inferred file pairing. The synthetic
  example previews transfer only. Graph-derived JSON and candidate TSV
  retain the graph line, original fields, declared origin, converted
  endpoints and SHA-256 of parsed UTF-8 graph text; path-derived scans also
  retain cycle text hash, path occurrence and structural audit context.
  Parallel edges remain selectable separately but have indistinguishable
  read geometry when endpoints coincide. Closure evidence concerns one
  junction, not phasing, the full circular path, or physical ecDNA.

- In **Graph-to-path consistency**, enable **Profile read evidence across
  this path** after choosing a reported path. Explicitly declare the graph
  origin and matching paired-input/BAM sample and GRCh37/GRCh38 assembly.
  The scan plan retains every audited junction-check occurrence, including
  tiled-fragment joins, circular closure, linear source ends, missing graph
  checks and unsupported/invalid endpoints. Only matched discordant internal
  edges with distinct oriented endpoints are eligible. Each unordered
  oriented endpoint pair is scanned once per run; repeated occurrences
  and parallel records share the scan ID and candidate counts. The canonical
  endpoint order is independent of path traversal. A path with structural
  discrepancies can have partial eligible checks; unmapped interiors are
  not inferred. Declare a unique-junction budget (default 50, maximum 500);
  exceeding it aborts the run before scanning, and each individual scan
  retains its existing window record limit. Completed scans distinguish
  observed partner, SA-only and no detected candidate; mapped/eligible
  window availability is separate. Missing BAM contigs, invalid coordinates
  and failed scans retain null counts, not zeros. Exact contig names are
  required. Export the unique pair and occurrence TSVs and the full JSON
  (all candidate records, settings, decoded input hashes and user-declared
  sample/assembly). Select a completed scan and inspect its retained read
  pair without fetching BAM records again. Counts across completed pairs
  may share read group/name keys; the reported union is not a count of
  path-spanning molecules. This is a set of independent pairwise alignment
  inspections, not full-path phasing, an ecDNA score, or a classification.

- Select **Integrated report** to generate one evidence snapshot for a
  selected path in paired AA-compatible inputs. Reported topology, structural
  junction/fragment checks and **all-path** copy-number flow are retained;
  on selected-path capacity groups, selected traversal demand is a separate
  contribution, not a replacement for total path demand. Optionally add
  local GTF and BED annotation files (plain text or gzip) and an indexed
  long-read BAM. Confirm the shared origin, sample and matching assemblies
  explicitly before using external evidence. Annotation source bytes are
  SHA-256 hashed and BAM provenance records filename, file size and
  modification time (not a full BAM checksum). The existing bounded
  path-junction scanner is invoked for this report, with no read realignment.
  Missing, omitted, failed and partially assessed modules are explicit;
  absent evidence is never imputed as negative ecDNA evidence. Pathless
  inputs can generate inventory/graph-capacity reports. Download a ZIP
  containing a portable static HTML summary (up to 50 detail rows per
  section), full JSON and complete nonempty TSV tables. The JSON is the
  authoritative snapshot including settings and input hashes. Candidate read
  identifiers may be sensitive; share the ZIP only when authorized.
  No composite score, classification or full-path phasing is inferred.


- Optionally include an **external AmpliconClassifier profile** in the
  integrated report. Supply its local `*_amplicon_classification_profiles.tsv`,
  the exact classifier sample prefix in **Report declared paired-input sample**,
  the literal amplicon index (e.g. `amplicon3`, not a path ID), and the matching
  declared reference assembly. Confirm that classification was performed on
  these paired AA inputs. The optional classifier version is user-declared;
  origin is not needed to match a TSV key. Only the exact unique matching row
  is exported, with original column names and text values, source line, source
  file SHA-256, row/match counts and declarations. The documented minimum
  schema is `sample_name`, `amplicon_number`,
  `amplicon_decomposition_class`, `ecDNA+`, and `BFB+`; optional columns
  (including newer `FAN+`, experimental counts and diagnostics) are preserved
  without coercion. No match, ambiguous keys, malformed input, missing
  columns and unavailable values are not interpreted as negative calls.
  Independent classifier flags can co-occur. The prediction applies to the
  **entire AA amplicon**, not the selected path or each circular closure.
  GenomeLoom does not run AmpliconClassifier, infer a classification, validate
  its predictions, or confirm physical ecDNA. See the
  [AmpliconClassifier output documentation](https://github.com/AmpliconSuite/AmpliconClassifier#3-outputs).
  Reports use schema version 2 with the additive `classifier` section and
  optional classifier provenance and reported-row TSVs.

- Select **Classifier features** to inspect a local AmpliconClassifier run
  with the original paired AA files. Specify the run directory, output prefix,
  exact sample name and literal amplicon index, matching reference assembly
  and confirm pairing. The matching profile must be unique. Each matching
  feature BED is retained separately, including `unknown_*` outputs.
  BED coordinates are 0-based half-open. Reference spans union overlapping
  rows; the original rows and raw fields remain available. Exact feature keys
  associate basic properties, complexity (both documented and observed
  sample/amplicon header pairs), genes, context and reported graph links.
  Optional tables have separate missing, malformed, unmatched and ambiguous
  states; no aliases are guessed for unknown features. Source byte hashes
  and row numbers are included. A graph basename match is descriptive only;
  raw paths from the classifier mapping table are never opened.
  Optionally select an original AA path and explicitly declare its coordinate
  origin to inspect spatial overlap. Unique reference overlap unions repeated
  sequence; path-coordinate overlap counts traversals but unions overlapping
  BED rows. Neither measure assigns a classifier label to the path. Annotated
  cycles may be filtered or changed by the classifier and are not matched by
  cycle ID. Feature context (e.g. BFB-like) is not substituted for the separate
  amplicon classification flags. Export a standalone JSON of the imported
  feature snapshot and optional selected overlap. See the [classifier output format](https://github.com/AmpliconSuite/AmpliconClassifier#3-outputs).

- In **Integrated report**, optionally tick **Include classifier feature
  intervals and metadata** after providing a matched classifier profile.
  GenomeLoom locates the documented sibling files using the exact profile
  filename prefix and parent directory; no extra paths are necessary. The
  amplicon profile hash and matched row must be identical across the two
  imports. All feature intervals, raw metadata records and per-source
  provenance are included, with optional spatial overlap for the selected
  original AA path when a coordinate origin is declared. Missing or
  ambiguous feature evidence remains explicit, without changing other
  report sections. Feature metadata is independent of the amplicon-level
  classifier flags, and the feature/path overlap does not assign a
  classification. The feature-enabled report uses additive schema version
  3 and feature TSVs; reports without the feature option retain schema
  version 2. HTML is a bounded preview and JSON retains the full records.

### Load a local amplicon project once

Open **Load a project folder (optional)** in Amplicon Explorer, enter the
local directory and scan. Select a colocated pair named
`<sample>_ampliconN_cycles.txt` and `<sample>_ampliconN_graph.txt` and optionally
a conventionally named classifier profile with one exact matching row.
Candidates from different directories remain distinct (including copies).
Declare the assembly and original AA coordinate origin (or leave origin
unspecified to disable spatial projection), confirm the AA pairing and,
if using an external profile, confirm classifier pairing separately.

The loaded project reuses AA texts, sample, assembly and origin in
Reconstructed paths, Breakpoint graph, Graph-to-path consistency,
Copy-number flow, Path annotations, Classifier features and Integrated report.
Graph-derived BAM inspection also reuses the project origin and sample; BAM
and annotation compatibility still require independent user declarations.
Standalone breakpoint evidence and the existing manual workflows remain
available. Select **Clear project** to return to manual mode or change the
project. Clearing/loading invalidates dependent evidence snapshots.

Discovery is read-only and bounded (five directory levels below the root,
10,000 entries, 100 classifier profiles and 40 MiB aggregate profile reads,
with a 20 MiB per-file limit). Hidden entries and symlinks are skipped during
discovery. Only conventional colocated pairs are offered; limits, unreadable
inputs and ambiguous profile keys are reported. This makes no claim about
sample identity, input compatibility or the completeness of an inventory.
AA input text is a session snapshot; classifier outputs are read on request,
with the selected profile checksum rechecked. Clear and rescan to refresh
the AA pair or change the profile. Project-generated reports include the
root-relative input selections and raw file checksums in their provenance.

### Unified Amplicon dashboard

Loading a confirmed project opens **Dashboard**, which summarizes reported
path topology, graph consistency, graph edges and all-path copy-number
allocation with the same established audit functions. The external
classifier panel displays the exact matched amplicon-level profile fields
and rechecks the selected raw profile digest. No classifier, BAM scan or
annotation import is launched automatically. Without a local project,
Dashboard displays a clearly marked invented demonstration.

Use the single **Project path** selector above the analysis navigation.
Reconstructed paths, Graph-to-path consistency (including its junction
BAM tools), Path annotations, Classifier features, Integrated report and
Integrated visualisation use that ID without another path selector. Breakpoint graph and Copy-number
flow still show the whole reported amplicon; standalone Breakpoint read
evidence still requires its own endpoints and BAM declarations. Changing
paths invalidates selected-path report and BAM snapshots, but retains the
path-independent imported classifier feature inventory. Optional GTF/BED
and BAM input/compatibility declarations remain in their corresponding
views; they are not automatically transferred between annotation and report
forms. Clear the project to return to the manual views and reset the path
selection.

The dashboard is a presentation of imported computational predictions and
existing bookkeeping checks, not a new biological assessment. Missing,
unavailable or negative-capacity flow results are not displayed as zero
over-allocation. The classifier flags describe the entire reported
amplicon, not the selected path or physical DNA localization. To compare
dashboard summary values to the existing report for a confirmed local
project, run `validation/validate_project_loader.py` with its existing arguments and
the optional `--dashboard` flag.

### Integrated multilayer visualisation

Open **Integrated visualisation** after selecting a project and path.
Generate the integrated evidence report if no matching snapshot exists.
Optional compatible local gene GTF/GTF.gz, regulatory BED/BED.gz and indexed
BAM inputs use the same explicit sample/reference/origin declarations as
the integrated report. With a matched project classifier profile, include
classifier feature intervals and metadata to plot those records. The
visualisation and report reuse the exact same generated snapshot; changes
to visible layers or zoom do not rescan BAM or rerun projections. Use
**Configure or regenerate evidence snapshot** to explicitly replace it.

The **Reconstruction viewer** provides coordinated linear tracks and,
for reported cyclic paths, concentric circular tracks. The same 0-based
half-open traversal coordinates place every fragment occurrence, oriented
annotation projection, external classifier interval, structural junction
check and optional BAM candidate scan. Hover reveals original coordinates
and native IDs. Intervals occupying overlapping path positions use separate
lanes; hatch patterns distinguish partial pieces. The circular view draws
one closure marker per junction layer, while the linear view shows the
same closure at both ends.

When the all-path graph flow audit is available, a graph sequence copy-number
track replays the original graph sequence edges in traversal order. The
linear chart has a dedicated numeric CN axis; the circular chart encodes
the same caller values by color. Neither track estimates molecular dosage
or converts caller abundance. Repeated graph edges retain their original
CN for every traversal; all-path demand and selected-path group contribution
remain separate. Negative graph CN is retained and flagged, and an unavailable
audit is not filled with zero values.

Select an individual fragment occurrence to highlight it and inspect its
native coordinates, graph mapping, sequence CN tiles, overlapping annotation
and classifier pieces, and incident structural junctions and scan statuses.
The linear view can focus the exact interval of the selected occurrence.
Changing layout, selection, focus or visible layers does not recompute the
report. Repeated junctions can share a scan ID; do not sum them as independent
counts. Missing inputs, unavailable scans and completed scans with zero
candidates remain distinct.

Use the plot camera to export SVG, or download a standalone HTML figure
and full figure data JSON. These presentation exports omit individual
candidate read keys; the separate integrated report bundle retains full
evidence when requested. The figure-data JSON preserves every coordinate
record and status even when tracks are hidden or the view is focused.
The renderer rejects selections above the 20,000-mark budget or lane/ring
limits (65 linear lanes, circular radial budget of 20 units); reduce visible
layers or use linear tracks rather than silently truncating records.
The graph-backed viewer uses an integrated AA-compatible paired report.
Native AA, CoRAL and Decoil reconstructions remain separately accessible.

#### Figure settings and publication export

Expand **Figure settings** to choose Interactive, Manuscript or Presentation.
Manuscript and Presentation profiles adjust typography, export dimensions and
circular path landmarks; they do not change the trace geometry or evidence.
A custom title is optional; invented data remain visibly identified. The
plot camera downloads a scalable SVG using the indicated pixel dimensions,
rather than a guaranteed journal-specific page layout or point size.

**Download figure package (ZIP)** contains a self-contained HTML figure,
draft plain-text caption, complete figure data JSON, editable Plotly figure
JSON and a manifest with source-report SHA-256, exact figure settings/config
and SHA-256 and byte count for each payload. The SVG is downloaded separately
from the chart camera (also available in the standalone HTML). Free browser
zoom is not persisted; use **Focus selected fragment** to record a reproducible
viewport. Hidden layers and all fragments remain in the full JSON.
The caption states which layers were visible, which evidence was unavailable
and what the analysis cannot establish. Review the draft, sample identifiers
and source metadata before publication. No individual read identifiers are
introduced by these exports. No new reconstruction, annotation projection,
copy-number calculation or BAM scan is triggered by figure settings.

For a real-project regression, add `--publication` alongside `--multilayer`
to `validation/validate_project_loader.py` to check both supported layouts, exact
figure geometry, complete data, package hashes and caption/source consistency.

The view adds no reconstruction, classifier predictions, biological or
clinical validation. The overlay is coordinate overlap, not physical ecDNA
assignment or proof of gene integrity. For a confirmed local project, add
`--multilayer` to `validation/validate_project_loader.py` (optionally with
`--gene-gtf` and/or `--regulatory-bed` for compatible reference tracks) to
compare figure data and rendered coordinates with the existing report.

### Architecture comparison (exact normalized reference traversal)

Select **Native & compare → Architecture comparison** in Amplicon Explorer. With a loaded
project, the shared project path is input A; compare it to another path
from that project or to a user-declared compatible external cycles file.
Without a project, use the invented demonstration or two local/uploaded
AA-compatible cycles text files. Both external inputs need matching sample
and reference assembly declarations, explicit coordinate origins and
pairing confirmation. Only supported inclusive source conventions are
accepted; there is no alias conversion, liftover or automatic caller-format
inference. Native JaBbA graph import is not implemented.

The comparison converts source coordinates to 0-based half-open spans,
merges adjacent collinear spans with the same orientation (including
across a circular path's arbitrary starting boundary), and canonicalizes
cyclic rotations and whole-path reversal. Exact equality compares ordered
canonical blocks and reported topology, independently of segment IDs or
reported copy counts. Repeated traversals, gaps, orientation changes and
overlaps remain explicit.

Separate metrics describe unique-reference intersection and Jaccard
overlap, per-base traversal multiplicity intersection and Jaccard overlap,
and exact non-collinear oriented junction multisets (including cyclic
closure once). Coverage/multiplicity metrics ignore orientation and order;
junction inventories can agree despite different full path order.
Oriented endpoints are 0-based interbase positions with retained sequence
side, not BAM breakend positions. No composite confidence score, caller
ranking, sequence realignment, reconstruction refinement or biological
classification is produced. Export JSON retains original and canonical
coordinates, multiplicity partitions, junction counts and input digests.

`validation/validate_architecture_comparison.py` tests invariance to deliberate
coordinate-origin conversion, splitting, reversal and cyclic rotation,
and discriminates repeated traversals and changed topology using
transformed variants of a declared existing input. These are software
checks, not a comparison of independent caller reconstructions.

### Cross-caller amplicon candidate matching (experimental numerical engine)

The `genomeloom.amplicon_matching` module compares complete inventories of
AA-compatible graph sequence-edge footprints before comparing individual paths.
An input record is identified by its graph filename, not by an assumed common
amplicon number. Declare both reference assemblies, original inclusive
coordinate origins, caller labels and specimen-pairing status. Unverified
specimen pairing and exploratory coordinate assumptions are explicitly retained
in the result. No liftover or chromosome-name aliasing is performed.

Sequence endpoints are normalized to 0-based half-open intervals then unioned
per chromosome; overlapping, repeated and adjacent edges are counted only
once. Reported Size, read counts, copy number, breakpoint links and path order
are not interpreted by this module. Each pair reports unique reference lengths,
shared bases, both reciprocal coverage fractions and Jaccard similarity.
Every positive intersection creates a link in a bipartite graph. Its connected
components retain one-to-one, one-to-many, many-to-one, many-to-many and isolated
unmatched records. A component may contain indirect connections; it does not
imply all member pairs overlap, identify a physical molecule or establish
reconstruction accuracy. All zero-overlap pair rows remain available. No
forced assignment, biological threshold or confidence score is introduced.

`validation/validate_amplicon_matching.py` replays the preliminary AA–CoRAL TSV against
the extracted raw graph checksums and both CoRAL inclusive origin assumptions.
It emits separate JSON and pair TSV snapshots and reports changes in positive
links, component membership and intersection sizes. This is an exploratory
software replay, not proof of actual coordinate origin or specimen pairing.
In **Amplicon Explorer → Native & compare → Cross-caller amplicon matching**, try the invented
demonstration or choose **Local graph folders**. Supply the two directories
containing the selected `*_graph.txt` inventories (nonrecursive). Declare
caller, sample label, reference assembly and origin separately, retain
unverified specimen pairing unless independently established, then submit.
The matching view is independent of the loaded single-path project. It shows
a Jaccard/reciprocal-coverage matrix, all overlap-connected groups including
unmatched records, and sortable pair rows (positive-only or complete). The
optional alternate input B origin assessment preserves both snapshots and
reports changes in links, groups and the maximum shared-span difference; it
does not verify an origin. Display changes/downloads reuse the last submitted
snapshot. JSON preserves both scenarios and checksums; TSV always includes
every pair in the displayed scenario, regardless of the visible table filter.
Re-submit to read changed graph files or declarations.

### Cross-caller junction reconciliation workspace

In **Amplicon Explorer → Native & compare → Cross-caller amplicon matching**, run the existing
graph-folder comparison, then choose **Junction reconciliation** under
**Cross-caller workspace**. The invented demonstration works without data
or BAM files. For local input, the two selected folders must have
AmpliconArchitect/CoRAL `*_graph.txt` files and corresponding
`*_cycles.txt` files sharing each stem. Choose a coordinate scenario and an
overlap-connected group, confirm the cycles/graph/source conventions, and
build the comparison. The app reads only the selected group's files,
rechecks its graph checksums against the last submitted matching snapshot,
and records the cycles checksums. File pairing remains user-attested;
this is not a graph-to-path consistency or biological pairing check.
Changed matching inventories require a fresh graph comparison.

The junction proximity control is independent of the BAM scan settings.
The summary shows exact oriented, near oriented and orientation-discordant
candidate pairs. Small candidate sets have a two-column link diagram with
all candidate relationships; larger sets use the filterable paginated
table. All reported junction keys (including keys with no candidate) and
source transition occurrences are accessible separately. The optional
alternative-origin summary uses identical overlap group membership and
the same loaded source bytes; it does not select an origin. Unmatched and
empty-path groups stay unassessed. The comparison JSON includes all
source-qualified junction occurrences, candidate mappings, declarations,
source checksums and available origin comparison; the TSV contains all
candidate pairs regardless of the visible table filter.

Optionally inspect one or two local indexed **unpaired long-read BAMs**
using the dataset-scoped evidence engine. Declare the linkage to each
source sample/reference, record a provenance note and explicitly accept
the displayed coordinate assumptions. Other-caller coordinates are
optional additional questions in that BAM, not the other caller's read
evidence. The view reports completed queries, coverage, candidate counts
and same-dataset read-key overlap separately per BAM; export the complete
dataset evidence JSON if needed. No scans run without submission, and
changing the group, scenario or proximity window invalidates the displayed
BAM result. The invented demonstration never reads a real BAM. There is
no paired-end evidence integration, consensus, reconstruction or
physical ecDNA validation. The original Genome Browser remains unchanged.
Decoil's native import engine is separate; this graph-folder workspace
currently accepts AA/CoRAL only.

`validation/validate_reconciliation_workspace.py` replays the UI data workflow on
the existing AA–CoRAL matching, disagreement and query-plan validation
outputs for both origins and an explicitly selected matching proximity
window. It compares all selected group records, source checksums, complete
candidate/endpoint mapping inventories and JSON/TSV exports. No downloads
or real BAM scans are required. Streamlit AppTest regressions exercise the
invented workflow and small local indexed-BAM fixture.

### Decoil reconstruction import (experimental parser)

The `genomeloom.decoil_import` module reads the ordered Decoil reconstruction
BED-like TSV and an optional `summary.txt` as a separate caller-native
inventory. It retains circular IDs (including zero), compound fragment IDs,
strand, every repeated occurrence, all original fields and source line
numbers, and source checksums. Summary records are joined only by exact
circular ID; missing, ambiguous and summary-only IDs remain explicit. Empty
or filtered inventories are not evidence of ecDNA absence. Estimated
proportions and fragment coverage are retained separately, not renamed
as AA copy counts. Lengths use end minus start and are compared
exactly with reported decimal megabase sizes where available; agreement
does not determine the original coordinate origin. No graph or AA cycles
file is synthesized. The native reconstruction workspace described below
can compare explicitly selected paths under compatible declarations.

The checksum-pinned replay script `validation/validate_decoil_import.py` validates the
published Decoil-viz example (Zenodo record 10679429, as documented at
https://github.com/madagiurgiu25/decoil-viz/blob/main/docs/example.md).
Run it with `--root` pointing to the directory containing the published
`reconstruct.ecDNA.filtered.bed` and `summary.txt` and a separate output
directory supplied via `--out`. No Decoil installation, genome FASTA or BAM
is required. The report is a software import validation, not a reconstruction
accuracy benchmark.

### Unified caller-independent architecture model (experimental engine)

The `genomeloom.unified_architecture` module provides caller-native adapters
for AmpliconArchitect/CoRAL cycles and Decoil reconstruction TSVs. It keeps
ordered native fragment occurrences, raw paths and abundance fields,
source checksums, and separately declared sample and reference assembly.
Native identifiers are never equated across caller inventories.
For unresolved coordinate declarations no normalized geometry is generated.
For an explicitly declared origin, geometry is represented as ordered
0-based half-open reference spans with cumulative traversal offsets, then
collinear-normalized blocks, orientation/rotation canonical blocks, and
oriented junction occurrence inventories using the existing architecture
comparison functions. AA and CoRAL support inclusive origins; for Decoil
both possible half-open origins can be replayed as explicit hypotheses.
A user-attested origin requires a provenance note; the application does
not verify that note. Published toy example record 10679429 gives no
software version, so its original coordinate origin remains unresolved.
Reported AA path copy counts, Decoil estimated proportions and Decoil
fragment coverage remain different fields. No sample pairing, annotation
of a biological molecule, de novo reconstruction, or cross-caller
consensus is inferred. This is a separate ecDNA analysis engine; the
general Genome Browser interface is unchanged.

`validation/validate_unified_architecture.py` replays the previously extracted
COLO320DM AA/CoRAL cycle inventories against their manifest and existing
geometry implementation, and independently checks the checksum-pinned
Decoil toy example under unresolved and two explicitly exploratory origin
declarations. Supply `--cross-caller-root`, `--decoil-root` and `--out`.
The two real datasets are not compared as matched specimens, and this
validation does not establish a coordinate origin or reconstruction accuracy.

### Native reconstructions (AA / CoRAL / Decoil)

In **Amplicon Explorer → Native & compare → Native reconstructions**, explore one caller-native
output or compare two explicitly selected reported paths from different
callers. Start with the invented demonstration; it includes a split,
reverse-orientation cyclic repeat that is equivalent after normalization.
For real data select **Local reconstruction files**, choose the caller and
enter the local cycles text (AA/CoRAL) or reconstruction BED-like TSV
(Decoil). For Decoil, an optional native summary TSV retains its original
metadata. The native viewer works without a declared coordinate origin or
reference assembly: ordered occurrences, exact traversal-relative offsets,
original reference fields, distinct native abundance values and proportional
circular/linear diagrams remain available. Native display choices and the last
loaded source snapshot are retained while visiting another section; a comparison
acknowledgment is not automatically restored. Summary-only records remain
explicit, and JSON plus complete selected-occurrence TSV downloads preserve
source information.

For comparison only, provide both sample labels, a compatible known reference
assembly, explicit original coordinate origins and a specimen-pairing
declaration. Unverified pairing or assumed origins remain exploratory.
Compare exact canonical traversal, unique reference and repeat-aware
multiplicity overlap, and exact/near oriented junction candidate pairs.
No BAM is scanned by this view; no preferred reconstruction or physical
ecDNA classification is inferred. The graph-folder matching workflow remains
AA-compatible graph based. No Decoil graph is synthesized and the general
Genome Browser is unchanged.

For the published Decoil-viz toy example, leave assembly and coordinate
origin unresolved unless separately supported. Do not pair it with the
COLO320DM AA/CoRAL data. The optional
`validation/validate_native_reconstruction_workspace.py` checks the pinned published
files against the prior `decoil_origin_snapshots.json` generated by
`validation/validate_unified_architecture.py`, and independently replays all native
display rows and complete TSV exports. Its cross-format comparisons use
invented fixtures only. Pass `--root`, `--prior` and `--out`.

### Cross-caller oriented junction disagreement graph (experimental engine)

The `genomeloom.junction_disagreement` module accepts two explicitly selected
groups of unified caller-native inventories. Within each side every source
file and path record has a qualified identifier, so records with the same
numeric path ID in different amplicons stay distinct. Reference assembly
must be the same and each origin must be declared; unresolved origins
cannot be used. Unverified specimen pairing and exploratory coordinate
assumptions remain explicitly marked. The module does not automatically
pair paths, infer a common specimen or compare copy counts with Decoil
estimated proportions.

The graph contains a node for each retained reference side at a 0-based
interbase boundary, and an undirected edge for each distinct exact oriented
non-collinear adjacency (including self-loops). Edges carry every original
path transition, with source-qualified path identifiers, fragment occurrence
indices, fragment IDs, source line numbers, traversal boundary offsets,
exit/entry retained sides and explicit cyclic closure status. Adjacent
collinear sequence continuations are excluded. All transitions are
cross-checked against the unified canonical junction occurrence inventory.
Repeated junction occurrences within a path and repeated reported paths
remain separate; counts are not counts of molecules or reads. Every path,
including a path with no non-collinear junctions, remains in the inventory.

Both sides' reported paths are compared as sets of exact junction keys.
Shared, caller-A-only and caller-B-only reports are descriptive categories,
not claims of biological presence/absence or an assessment of caller
accuracy. If either inventory contains no reported paths, edge relationships
against it remain unassessed. No junction tolerance, realignment, forced
assignment, path reconstruction, scoring or consensus is performed.

`validation/validate_junction_disagreement.py` checks the existing COLO320DM AA/CoRAL
source manifest and replays the prior graph-footprint overlap components
under both origin scenarios. It independently derives all native path
junction transitions and checks source-qualified incidence rows, multiplicities
and categories. Unmatched components are retained but not compared. The
two separately exported JSON reports and group TSV must not be interpreted
as evidence of specimen identity or verified coordinate origin. Decoil
adaptation is covered by invented fixtures, not a matched real-data Decoil
comparison. This is a separate ecDNA analysis engine; it does not change
the Genome Browser or add a new UI yet.

### Junction coordinate sensitivity and proximity candidates (experimental engine)

The `genomeloom.junction_uncertainty` module takes an existing junction
disagreement snapshot and an explicit integer maximum distance (bp) at
each of two endpoints. It indexes candidate pairs by chromosome pair and
first endpoint coordinate, then checks both endpoint permutations. Exact
oriented, nearby orientation-compatible and coordinate-near
orientation-discordant categories are distinct. All admissible mappings
and their signed B-minus-A coordinate differences and side agreement are
retained. A pair can have multiple admissible mappings and a reported key
can have multiple candidate partners. No nearest-neighbour assignment,
breakpoint adjustment, inferred uncertainty interval or evidence score
is produced. Missing comparison paths are not zero candidates.

Comparisons of alternative coordinate conventions track each side's
exact junction key by a hash of the complete original source-qualified
transition lineage, not by scenario-local edge number. Source and path
inventories, raw transition identities and declared coordinate shifts
must agree; changing group or lineage partitions is not silently reconciled.
The same native candidate pair can move between relationship categories
as the origin or distance window changes. Both original scenario
declarations and graph snapshot hashes are preserved. The window is a
sensitivity parameter and does not establish a biological breakpoint
error bound or validate a coordinate origin.

`validation/validate_junction_uncertainty.py` reads the two prior AA–CoRAL junction
disagreement JSON snapshots from `--root`, compares identical overlap
components under explicitly supplied `--tolerances` (including zero),
and independently verifies all bounded Cartesian endpoint mappings and
category transitions. It retains unmatched components without assessment.
Example diagnostic windows: 0, 1, 5, 10 and 50 bp; these are not
biological thresholds. The origin scenarios remain exploratory and
neither is preferred by maximizing agreement. Output JSON and summary TSV
are written to `--out`. No Genome Browser or UI changes.

### Dataset-scoped junction evidence reconciliation (experimental engine)

The `genomeloom.junction_reconciliation_evidence` engine prepares a
BAM-free scan inventory from a declared-coordinate junction disagreement
snapshot and its proximity candidates. An interbase boundary with retained
sequence on the right maps to the 1-based included base **boundary + 1**
and BAM alignment end **L**; a boundary retaining sequence on the left
maps to included base **boundary** and alignment end **R**. Identical
oriented endpoints and invalid included bases remain explicitly ineligible.
All original side-specific junction lineages and occurrence counts are
retained. Exact common coordinates reuse one query within a dataset;
different nearby or differently oriented coordinates are separate queries.

For actual scans, declare each local indexed unpaired long-read BAM
individually using `DatasetDeclaration` (dataset ID, linked source side,
sample, assembly and an explicit provenance note). The linked side is
user-attested, not inferred from read names or sample labels. The sample
and reference assembly declarations must match that source. This explicit
acknowledgement includes the normalized coordinate assumptions. The
default is to inspect only the linked caller's coordinates; opting into
`include_other_side=True` allows other-caller coordinate questions in the
**same BAM**, without asserting anything about the other specimen.
The same physical BAM cannot be registered twice within a run. File
metadata and available BAM header read groups are recorded, not a full
BAM-content checksum or proof of specimen identity. No remote BAM
retrieval or indexing is performed.

`inspect_junction_datasets` reuses the bounded direct SA-link scanner and
retains complete scan results, failure/coverage status and a per-dataset
candidate query table. The proximity window and BAM endpoint tolerance
are independent explicit parameters. For two completed coordinate
queries within a BAM, candidate read-key overlap is recorded (the same
exact scan is explicitly labelled). This avoids mistaking shared reads
for independent votes. It does not identify independent molecules or
transfer evidence between datasets. A bounded read-key overlap calculation
can be unavailable even when both scans completed. Separate datasets
are never pooled, and their read names, counts and caller-native
abundances are not treated as comparable confidence scores. Paired-end
read evidence is not handled by this scanner; a paired-end AA dataset
should not be supplied as an unpaired long-read dataset. Unrequested,
unavailable, no-coverage and no-candidate results remain distinct.

`validation/validate_junction_reconciliation_evidence.py` reads the existing two
AA–CoRAL junction disagreement snapshots from `--root`. It independently
replays included-base/end conversion and native occurrence counts for
both exploratory origins, retaining unmatched components. No BAM is
associated with these real reported architectures. A separate, clearly
invented indexed-BAM fixture uses two tiny temporary datasets to validate
direct scanner replay, exact scan reuse, separate near queries, overlapping
read keys and unrequested evidence; no downloads are needed. It writes
the real coordinate plan JSON, an invented-only evidence JSON and a compact
summary TSV to `--out`. This is software validation, not biological
validation of disagreement or reconstruction accuracy. No UI or general
Genome Browser changes.

### All-path architecture reconciliation

In **Architecture comparison**, select **Entire path inventories**. The
loaded project's entire reported path set is input A; input B can be the
same project (a labelled self-comparison) or an independently supplied
AA-compatible cycles text. Without a project, use two declared external
inputs or the explicitly invented multi-path demonstration.

Each path is normalized once. Exact equivalence classes group canonical
ordered reference traversals with identical reported topology. All original
path IDs and copy-count fields are retained, including duplicate exact
records. One-to-one classes contain one record per input; many-to-one,
one-to-many and many-to-many classes are non-unique and never force a
partner selection. Class record counts are not biological copy counts.
A non-exact counterpart may share the same nonempty oriented junction
multiset, some oriented junctions, reference intervals only, or neither.
These are descriptive categories, not a match ranking or score.

The Cartesian matrix contains every A×B comparison (exact normalized
equality, unique-reference and traversal-multiplicity Jaccard overlap,
and oriented-junction Jaccard overlap selectable independently).
Reference and multiplicity overlap ignore order and direction; exact
traversal equality compares order. Empty junction sets yield undefined
junction Jaccard rather than zero or perfect agreement. Empty path
inventories yield no assessed cross-input matches. Use the class table
and candidate inventories to review non-unique records, or open an
individual pair's original detailed comparison. The JSON export contains
all pairs, classes, input checksums, declarations, and original path
records; changing the matrix or selected detail reuses the same
whole-inventory snapshot.

To bound memory and CPU, requests exceeding 10,000 Cartesian pairs,
100,000 combined fragment occurrences, or five million estimated
profile-traversal work units are explicitly refused, not partially
sampled or silently truncated. These diagnostics do not reconcile
different assemblies, infer unreported structures, establish sample
identity, select a preferred caller, or validate physical ecDNA.

`validation/validate_architecture_reconciliation.py` compares a declared source
inventory to itself and a deliberately transformed inventory with one
extra duplicate-equivalent record. It checks every matrix row against
the established pairwise implementation, preserves ambiguity and checks
JSON export. These are replay and transformation regressions, not
independent multi-caller benchmarking.

## 📁 Data Inputs

GenomeLoom is designed to directly read the outputs from the EPI2ME pipelines.

| Track | Expected File |
| :--- | :--- |
| **Junction arcs** | `{alias}.wf_sv.vcf.gz` (Sniffles2; BND partners parsed from ALT) or `{alias}.wf-somatic-sv.vcf.gz` |
| **CN segments** | `{alias}.wf_cnv.vcf.gz` (Spectre) or any BED (`chrom start end cn`, e.g., QDNAseq or custom caller) |
| **Coverage dots** | `{alias}.regions.bed.gz` (`mosdepth`), converted to estimated CN |
| **Methylation** | `{alias}.wf_mods.bedmethyl.gz` (use `.1.` / `.2.` for HP1/HP2 phased data; `.ungrouped.` = reads without a haplotype, shown as "Unphased") |
| **Genes** | GTF (GENCODE "basic" recommended) or BED12; any `*.gtf*` in the folder is picked up |
| **Cytobands** | UCSC `cytoBand.txt.gz` (e.g., `hg38`) |

**Gene Track Logic:** One transcript per gene (`Ensembl_canonical` > `MANE_Select` > longest), packed into rows. Genes containing a breakpoint are drawn in red, always labelled, and shown even if their type is filtered out (e.g., `PVT1` is lncRNA). The junction table lists genes at each breakend.

> **Note:** `test_data/genes.gtf.gz` is synthetic and should only be used for testing.

Use **Output folder** mode for real data. Files are streamed in chunks and only rows inside your windows are kept, so a whole-genome bedMethyl doesn't need to fit in RAM. For even faster performance, run `bgzip` + `tabix -p bed` on the bedMethyl file and `pip install pysam`.

---

## 🖱️ Navigating the Plot

- **Click to Zoom:** Click a junction (arc dot or stub), gene label, CN segment, coverage, or methylation point to zoom there. A junction opens both breakends (one window if within 3 Mb, otherwise two side-by-side). Clicking requires Streamlit >= 1.35.
- **Controls:** Use **Back**, **Zoom out (3x)**, and **Reset** under the region box. Adjust the padding for click-zooms in the sidebar.
- **Y Scale:** Toggle between **Linear**, **Square root**, or **Log2(CN+1)**. Non-linear scales keep CN 1–3 readable next to high-level amplicons.
- **Coverage Scaling:** Coverage dots are scaled by the genome-wide median depth (autosomes, computed once), not the view median. You can set the depth manually for aneuploid tumours in the sidebar.

---

## 🔬 Advanced Features

### Somatic (Tumour/Normal) Data

- Outputs of `wf-somatic-variation` are recognized automatically.
- Read support is pulled from `FORMAT` `DV` or `AD` (compatible with Severus and older nanomonsv).
- Tumour and normal bedMethyl files are shown as two distinct methylation tracks.
- **Tumour/Normal Depth Ratio:** With a matched normal, CN is estimated from the ratio, which removes coverage biases shared by both samples.

Generate a synthetic somatic folder with:

```bash
genomeloom-demo somatic_data DEMO --somatic
```

### Whole-Chromosome Views

- **Gene density mode:** When more than 300 genes are in view, only flagged genes are drawn, with a grey gene-density histogram underneath.
- **Short events stay visible:** Arcs narrower than 0.6% of the view are widened around their midpoint so you don't miss focal events. Hover data and guide lines still point to the true breakpoints.
- **Centromeres:** Provide a UCSC cytoband file and centromeres will be shaded red (`cen`) while heterochromatin is shaded grey.
- **Arc Attachment:** If no CN segments are loaded, arc ends sit on the coverage-derived CN beside the breakpoint (median of 5 bins), not the baseline ploidy.

![GenomeLoom Whole Chromosome](whole_chromosome.png)

### Truth Set Benchmarking

- Provide a **Comparison SV VCF** (e.g., a GIAB or COLO829 truth set) in the sidebar to unlock the **Truth set** tab below the plot.
- Matches calls to truth junctions genome-wide (or just the current view) using a custom breakpoint tolerance (default 1 kb).
- Ignores SV type and end order (so a `DEL` call can match a `BND` truth record if the breakpoints match).
- Calculates **Precision** and **Recall**, and displays a table of matched, missed, and false-positive events.
- Click any row in the table to instantly zoom the main plot to that event.

![GenomeLoom Truth Set Benchmarking](truth_set.png)

> **Note:** "Not in truth" isn't always a false positive; truth sets often miss low-VAF or complex events.

### Imprinting Example (HG002)

Public ONT data (Genome in a Bottle HG002, `wf-human-variation`, `sup` basecalls) shows what the **HP1 − HP2** track is for. Near the start of *KCNQ1OT1* (chr11:2.6985–2.701 Mb, hg38), one haplotype is about 95% methylated and the other about 0%, over roughly 2.5 kb. The difference track shows it as a block at +90 to +97 points. This is the pattern expected at an imprinting control region (the KvDMR). The empty junction panel at the top was removed from the figure to save space.

![HP1 - HP2 methylation at KCNQ1OT1](imprinting_kcnq1ot1.png)

HP1 and HP2 are arbitrary haplotype labels from the phasing, not maternal and paternal.

To reproduce (about 1.5 GB):

```bash
mkdir hg002 && cd hg002
B=https://ont-open-data.s3.amazonaws.com/giab_2025.01/analysis/wf-human-variation/sup/HG002/PAW70337/output
for f in SAMPLE.wf_mods.1.bedmethyl.gz SAMPLE.wf_mods.2.bedmethyl.gz SAMPLE.wf_mods.ungrouped.bedmethyl.gz; do
  curl -C - -O "$B/$f" && tabix -p bed "$f"      # the index makes region lookups take seconds
done
```

Then set the output folder to `hg002` in the sidebar, add a GENCODE GTF, select the HP1, HP2 and Unphased tracks, and open `chr11:2,690,000-2,710,000`. Set "Methylation points per view" to about 150, and the "HP1 − HP2 axis" to 100.

Not every locus can be phased: stretches without heterozygous SNVs (for example around *H19*, about 2.0 Mb, in this flow cell) have no haplotype tag, so HP1 and HP2 are empty there. Add the Unphased (or Aggregate) track to see them.

---

## 🖥️ Getting Real Outputs Without a Big Machine

`wf-human-variation` requires at least 16 CPUs / 32 GB RAM. If you don't have access to a powerful server, you have options:

- **Public Data:** Use EPI2ME's demo set (HG002 + mods) or the ONT Open Data datasets on AWS (`aws s3 ls --no-sign-request s3://ont-open-data/`).
- **HPC/Cluster:** Run the pipeline with `-profile singularity`, then copy back only the small outputs (VCFs, `regions.bed.gz`, `bedmethyl.gz`). That's a few hundred MB, not the CRAM.
- **Subset the BAM:** Run `samtools view -b in.bam chr8` first to extract a single chromosome. The pipeline will run much lighter on a laptop.

### Methylation tracks from a CRAM (no pipeline run)
If the reads carry `MM`/`ML` tags (and `HP` for phased data), you can make bedMethyl for one region yourself. This example streams 7 Mb of the public COLO829 tumour CRAM, and any CRAM or BAM works the same way:

```bash
export REF_PATH="https://ont-open-data.s3.amazonaws.com/colo829_2024.03/wf_somatic_variation/sup/ref_cache/%2s/%2s/%s"
samtools view -b https://ont-open-data.s3.amazonaws.com/colo829_2024.03/wf_somatic_variation/sup/COLO829_tumor.ht.cram \
  chr8:125000000-132000000 -o tumor.bam && samtools index tumor.bam
samtools faidx <reference.fasta> chr8 > chr8.fa && samtools faidx chr8.fa

samtools view -b -d HP:1 tumor.bam -o hp1.bam && samtools index hp1.bam
samtools view -b -d HP:2 tumor.bam -o hp2.bam && samtools index hp2.bam
for s in tumor hp1 hp2; do        # modkit 0.6.x
  modkit pileup $s.bam $s.bed --ref chr8.fa --cpg --combine-strands \
    --modified-bases 5mC 5hmC --region chr8:125000000-132000000
done
gzip -c tumor.bed > SAMPLE.wf_mods.bedmethyl.gz
gzip -c hp1.bed   > SAMPLE.wf_mods.1.bedmethyl.gz
gzip -c hp2.bed   > SAMPLE.wf_mods.2.bedmethyl.gz
```
Put the three files in your data folder. GenomeLoom picks them up by name. Option names differ between modkit versions, so check `modkit pileup --help` if one is rejected.

---

## 🧪 Testing

Run the automated tests to verify the parsers, breakend orientation, CN attachment, methylation column handling, and truth-set matching:

```bash
pip install -e ".[dev]"   # from a clone of the repository
pytest -q
```

*(This regenerates synthetic data in a temp folder and runs assertions against it.)*

---

## 📚 Citation

If you use GenomeLoom, please cite it (see [CITATION.cff](../CITATION.cff); GitHub's "Cite this repository" button reads it). Release notes are in [CHANGELOG.md](../CHANGELOG.md).

---

## 📜 License

This project is licensed under the MIT License. See the [LICENSE](../LICENSE) file for details.
