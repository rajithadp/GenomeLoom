# Saved caller concordance benchmark

This research utility compares an explicitly paired AmpliconArchitect (AA)
cycles/graph file with saved independent GenomeLoom candidate reports. It does
not call AA, align reads, scan a BAM, fit a classifier, change the reconstruction
algorithm, or select a preferred clustering setting. Neither caller is treated
as ground truth.

## Run

From the repository root in the GenomeLoom environment:

```bash
python -m validation.validate_caller_benchmark \
  --aa-bundle /path/to/COLO320DM_AA_benchmark.zip \
  --breakpoint-bundle /path/to/COLO320DM_breakpoint_validation.zip \
  --discovery-bundle /path/to/COLO320DM_dosage_validation.zip \
  --aa-sample COLO320DM_hg19 --aa-assembly GRCh37 \
  --cycles-member inputs/COLO320DM_hg19_amplicon3_cycles.txt \
  --graph-member inputs/COLO320DM_hg19_amplicon3_graph.txt \
  --evaluation-bp 10 --confirm-exploratory \
  --out /path/to/new_output
```

The AA archive must contain a `manifest.json` list of filename, size (`bytes`)
and SHA-256 records (`file`, `bytes`, `sha256`) covering every other archive
member. Only explicitly named paired geometry files are interpreted. Any
classification profile, including test-only examples, is ignored. The
breakpoint archive must contain the 0, 2, 5, 10 and 20 bp saved reports; the
dosage archive supplies `discovery.json` and `exact_reconstruction.json`.
No files are extracted. Use a new output directory.

## Comparison rules

- Every AA reported path must pass native graph consistency checks. Both
  0-based inclusive and 1-based inclusive AA coordinate hypotheses are reported,
  not selected from their level of agreement. GenomeLoom spans are 0-based
  half-open. Chromosome names are exact; no liftover or implicit aliases.
- Every saved GenomeLoom graph search and the complete saved discovery depth
  table are replayed. The exact dosage reconstruction, declared source header
  hash, BAM/BAI sizes and region plan must agree. Clustering scenarios retain
  exact pair inventory and support/span bounds; their settings differ only by
  reconstruction clustering tolerance. These checks do not prove full BAM
  identity or revalidate raw read support.
- Distinct internal AA discordant graph pairs, all reported path breakpoint
  pairs and cyclic path breakpoint pairs are separate inventories. AA pairs
  are eligible only if both oriented segment boundaries lie within scanned
  regions. AA external/source edges are not compared. Coordinate conversion
  accounts for AA inclusive endpoints and GenomeLoom segment-boundary sides.
- The evaluation tolerance is fixed across all five clustering settings
  (default 10 bp). Both endpoint sides and chromosomes must match, and both
  absolute coordinate differences must fit the tolerance. Endpoint ordering is
  immaterial. Exact matches, any-compatible matches and a deterministic
  maximum-cardinality one-to-one assignment are reported separately. An
  assignment is not necessarily unique. AA eligibility is defined before
  proximity matching. Below-threshold-only and neither categories use
  any-match compatibility; they are not false-negative estimates.
- Each AA cyclic path is compared with each generated GenomeLoom circle.
  Consecutive exact collinear blocks are merged, including at the circular
  origin; no fuzzy merge is used. Full traversal proximity requires the same
  block count and chromosome/orientation order (allowing circular rotation or
  whole-path reversal and strand inversion), with every endpoint within the
  fixed evaluation tolerance. Repeated blocks stay explicit. Exact
  canonical traversal agreement and reference multiplicity metrics are
  separately reported.
- Footprint comparison measures overlapping unique reference bases, not
  topology, copy number, or mixture abundance. The discovery seeds and padded
  reconstruction regions are compared separately with AA intervals, all paths,
  and cyclic paths. Pooled circle footprint ignores inter-candidate multiplicity.
- Search completeness refers only to the original declared bounds. Unmatched
  structures are not necessarily absent from a sample; matches do not establish
  physical ecDNA. AA sample, assembly and coordinate hypotheses are declared,
  not independently verified. Do not select thresholds on this sample and then
  claim independent accuracy on the same sample.

## Outputs

- `benchmark.json`: archive hashes, selected/ignored members, declarations,
  discovery plan, both origin scenarios, AA geometry inventories, all compatible
  junction mappings, exact/fixed one-to-one assignments, all circular pair
  metrics and saved search status.
- `summary.tsv`: one row per origin and clustering scenario, with graph
  junction counts, full-traversal match counts and pooled circular footprints.
- `architecture_matches.tsv`: all near full-traversal pairs (including exact
  matches); candidates and AA path IDs are scoped to their scenario.
- `region_footprints.tsv`: unique coverage overlap of AA reference footprints
  with discovery seeds and scanned regions.

The supplied COLO320DM archives are examples of cross-caller agreement, not
a biological validation dataset with an independently established architecture.
