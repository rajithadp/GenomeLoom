# Targeted split-link diagnostic

This is an experimental **read-only validation script**, not a new caller or
an evidence-recovery algorithm. It was designed to investigate the missing
chr6 connections in the COLO320DM coarse-to-adaptive expansion benchmark.
No application, graph, candidate, or threshold is modified.

## Run

Use the saved coordinate-sorted and indexed BAM and the corresponding
original exact regional or adaptive report bundle. For the COLO320DM
short-fragment recovery comparison, use
`COLO320DM_adaptive_validation_kh_aa8jl.zip` (which contains
`expanded_report_0bp.json`). A ZIP stored with a `.bundle` suffix also works.
The reference assembly and sample labels come from the saved graph.

```bash
python -m validation.validate_targeted_link_audit \
    --bam /path/to/COLO320DM_hg19.bam \
    --bundle /path/to/COLO320DM_adaptive_validation_kh_aa8jl.zip \
    --focus-chrom chr6 --confirm-bam \
    --out /path/to/new_output_directory
```

The same command can accept an original breakpoint or dosage validation
archive for other samples and selected focus chromosomes. The focus chromosome
must have a declared reconstruction interval. COLO320DM-specific published
target hypotheses are included only for COLO320DM / GRCh37 / chr6.

## Method

1. Replay the exact saved graph and candidate search using the original
   evidence settings, region plan, and search limits. Confirm the saved BAM
   header hash and BAM/BAI byte sizes and every strict exact variant read-key
   total. Check file stamps across the live scans. This is not a full-file
   hash or exact reference sequence comparison.
2. Fetch the same declared regions in a second bounded pass, retaining mapped
   alignment metadata including low-MAPQ records, large indels, and otherwise
   unsupported/secondary representations. Name-less/unmapped/invalid-span
   records are counted but cannot enter the detailed audit. Select groups
   with a nonsecondary actual record or parsed SA hint overlapping a declared
   focus-chromosome region. Keep actual records independently of the original
   structural filter.
3. For the selected read keys, request missing SA geometries at their indexed
   reference starts, once per unique start. Require matching RG/name on any
   recovered actual record. A matching start or reference span is not exact
   detailed alignment geometry; distinguish the outcomes. This is one
   nonrecursive SA-directed round, not genome-wide name-based read completion.
4. Enumerate potential cross-chromosome pairs of actual nonsecondary
   detailed-CIGAR representations, requiring monotone query starts AND ends
   for directional endpoints. Report signed query gap (negative indicates
   overlap), mapping quality, aligned length, max insertion/deletion,
   flags, reciprocal SA geometry, representation conflicts, adjacency in
   observed query order and original strict group status. Non-monotone
   pairs cannot receive directional endpoints. Check that the raw diagnostics
   account for every strict focus interchromosomal support key. Potential
   pairs need not be eligible, adjacent, mutually linked, or biologically
   valid; no pair is promoted to the graph. Exact strict status applies to
   the read-key/endpoint pair as a whole, not necessarily every raw
   representation producing the same endpoint pair.
5. Separately describe actual-to-SA-reported potential pairs using the
   reported query spans. These are **hints only**, even when a detailed
   partner later exists: actual pair rows remain independent. Missing
   hint partners do not constitute a junction.
6. Compare actual pairs and hint-only pairs with the four COLO320DM
   published boundary hypotheses at 10/100/1,000/10,000 bp evaluation
   distance. This uses 1-based inclusive published interval coordinates
   converted to interbase boundaries, under both the literal and the
   individually-inverted strand hypotheses. Their interpretation is not
   confirmed; the hypotheses never influence fetch, pairing, eligibility,
   accepted support, or candidate generation. Both chromosome and L/R
   boundary sides must agree and both endpoint distances must fit. Broad
   windows can hit unrelated junctions and are exploratory only.

## Output
- `audit.json`: source/replay checks and aggregate scan diagnostics.
- `actual_pair_summary.tsv`: distinct audit read-key counts per observed
  boundary pair; strict accepted and below-threshold counts kept separate.
- `actual_pair_observations.tsv`: detailed diagnostic actual record pair
  metadata with audit-local opaque read IDs; no real read names, RG tags,
  sequence, or qualities are exported.
- `SA_hint_pair_observations.tsv`: separate actual-to-SA summary hypotheses,
  with whether exact partner geometry existed before or after lookup.
- `published_target_summary.tsv`: target-compatible read-key unions and
  strict exact pair counts, independent of actual-to-SA hint counts. Empty
  for other samples.

Read-key counts are distinct RG/name groups, not independent molecules.
Failure/reason counts may overlap; pair-level failures are not equivalent to
the baseline group first-failure status. Pair rows can contain different
representations of one key and one boundary pair; never sum rows as support.
A raw pair with no listed diagnostic failures still is not accepted unless
its exact read-key/endpoint membership was recorded in the unchanged strict
baseline. Missing information in a bounded scan is not evidence that the
biological event is absent. Query overlap is not verified microhomology, and
large internal indels do not by themselves establish interchromosomal links.
No re-alignment or biological accuracy validation is performed.

The audit fails closed on exceeded fetch, lookup, representation, or pair
work limits, stale source, or graph replay mismatch; no partial audit is
published. Current hard bounds: 100,000 regional record occurrences;
2,000 SA lookup starts; 200,000 lookup record occurrences; 128 raw
representations per focused key; 500,000 actual-record comparisons;
100,000 hint work items. The same source BAM and adjacent BAI are opened
read-only; all outputs go to a new directory.
