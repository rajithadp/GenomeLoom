# Independent simulated truth benchmark (experimental v1)

This benchmark tests **candidate availability** in GenomeLoom without treating
Decoil, AmpliconArchitect, or another caller as ground truth. It is an invented,
transparent development benchmark, not a held-out test or biological validation.
No production reconstruction setting changes. No source from an external data set.

## Frozen panel

All coordinates are 0-based half-open. The synthetic reference has four independent
1.4 Mb uniform random DNA chromosomes. Seed 8172026 generates the reference;
each sample uses its own fixed derived seed. All samples have 2x nominal
background source-base depth on each chromosome (linear templates). Amplified templates
are sampled in addition to the background.

| Sample | Template architecture | Nominal added source-base depth |
|---|---|---|
| GL-SIM-01 | A circularized | 24x |
| GL-SIM-02 | A–B circle | 24x |
| GL-SIM-03 | A–C–D circle | 24x |
| GL-SIM-04 | A–C–C circle (repeat) | 24x |
| GL-SIM-05 | A–reverse(B)–C circle | 24x |
| GL-SIM-06 | A–C and A–reverse(B) circles | 24x and 12x |
| GL-SIM-07 | A–B–C **linear**, no closure | 24x |
| GL-SIM-08 | Background only | none |

A = chr1:186000–514000; B = chr1:853000–1157000;
C = chr2:245000–575000; D = chr3:345000–655000.
All unmarked orientations are forward. Lengths are deliberately large enough
to exercise the existing 100 kb detection windows; this does not assess
small-fragment sensitivity or adaptive discovery.

Reads have random lengths 8–20 kb (a final read may be shorter), uniformly
sampled starts (linear starts constrained to fit), random strand, exactly
2% rounded single-base substitution/insertion/deletion events at random sites
and constant quality characters. Reads are shuffled and identifiers contain
no origin information. Circular starts may wrap, linear starts never wrap.
Source-base totals equal nominal depths times template lengths, not actual
aligned depth or copy number. Repeated fragments contribute repeatedly.

This unusually simple error model is **not calibrated ONT**: no real repeats,
homopolymers with systematic errors, sequence/GC bias, ploidy, sequencing
artifacts, or realistic background rearrangement. The negative control
does not measure clinical specificity.

## Run locally (Ubuntu/WSL) using the existing GenomeLoom environment

Requires minimap2, samtools and pysam. Use two mapper threads and 256 MB
samtools sort memory per sorting thread. The 5.6 Mb reference is small.
No large download, no realignment of external data. The commands below run
a pilot; keep all truth results, including failures, before proceeding to
the remaining five samples.

```bash
conda activate genomeloom
cd ~/GenomeLoom
command -v minimap2
command -v samtools
python -c 'import pysam; print(pysam.__version__)'

WORK=$(mktemp -d "$HOME/genomeloom_validation/independent_sim_v1_XXXXXX")
echo "$WORK"

python -m validation.run_independent_simulation generate --out "$WORK/dataset"
python -m validation.run_independent_simulation run \
  --inputs "$WORK/dataset/inputs" --out "$WORK/results" \
  --samples GL-SIM-01 GL-SIM-04 GL-SIM-08 --threads 2
python -m validation.run_independent_simulation evaluate \
  --truth "$WORK/dataset/truth" --results "$WORK/results" --out "$WORK/pilot_evaluation"
```

Then run the remaining samples without overwriting the first results:

```bash
python -m validation.run_independent_simulation run \
  --inputs "$WORK/dataset/inputs" --out "$WORK/results" \
  --samples GL-SIM-02 GL-SIM-03 GL-SIM-05 GL-SIM-06 GL-SIM-07 --threads 2
python -m validation.run_independent_simulation evaluate \
  --truth "$WORK/dataset/truth" --results "$WORK/results" --out "$WORK/full_evaluation"
```

Each sample is aligned separately. The runner receives only the input directory
(reference, FASTQs, checksums), not the separate truth directory. It records
reference/read hashes, tool versions, graph settings, discovery, all scenarios
and their search bounds. The known design is not concealed from developers.
The six predeclared scenarios all share the same ordinary automatic discovery
regions and reference-run search bounds (8 runs, max atom multiplicity 3,
300 candidates per topology, 100000 expansions per topology):

- exact original graph (0 bp)
- ordinary clustering (20 bp)
- experimental coherent port projection (2, 5, 10, 20 bp)

There is no selection of a tolerance or a path using truth. Candidates are
not ranked by local profile fit, and this does not validate dosage fitting.
No reference-guided region expansion or additional evidence rules are used.

## Evaluation (fixed before running)

Primary breakpoint/architecture tolerance = **10 bp** on each endpoint;
secondary sensitivity tolerance = **50 bp**. All results are reported at both.
Scoring uses the independent template truth, not a caller output. The evaluator
replays each saved graph search and checks source/reference/read identities
and report hashes. It does not rerun alignments or verify biological truth.

- Discovery: covered fraction of the **unique** amplified reference span
  in selected padded regions.
- Junctions: unique undirected variant port pairs, matched one-to-one
  at the declared tolerance, requiring exact reference names and sides.
  Reference-contiguous joins are not variant truth. No fractional/double credit.
- Architecture: explicitly merge only collinear reference edges, then require
  the same ordered oriented runs and multiplicities with both boundaries within
  tolerance. Circles permit rotation/reverse complement; open candidates permit
  reverse complement only. One-to-one matching handles several true templates.
  Open walks may terminate at graph/region boundaries rather than physical
  template ends, so exact open-path recovery is a deliberately stringent check.
- Report junction precision/recall/F1 and architecture matching counts and
  fractions; the fraction of generated hypotheses matching known templates
  is not a calibrated precision of a classification tool. Blank values are
  undefined denominators. In negatives, circular candidate counts indicate
  hypothesized structures, **not validated biological false positives**.
- A discovery with no selected regions is recorded as not searched with no
  generated candidates; failed scenarios are not given zero scores.
  Candidate/expansion truncation is visible in the summary; missing a truth
  under truncation does not establish that it is absent from the graph.

The TSV lists each sample, scenario and tolerance; the JSON also contains the
matched template/candidate IDs. Keep this v1 panel as-is when iterating.
After examining these results, freeze a new, distinct simulation panel with
varied coverage, more realistic errors, complex repeats, small fragments,
and multiple independent seeds for a genuinely held-out evaluation.
