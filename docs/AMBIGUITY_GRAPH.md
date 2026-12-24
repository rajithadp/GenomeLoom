# Experimental ambiguity-aware breakpoint graph scenarios

## Scope and evidence policy

This is a research-only scenario generator, not the default GenomeLoom
reconstruction or a biological ecDNA/HSR classifier. It starts by replaying the
original strict BAM graph, all saved overlap/terminal-anchor tables and all four
sequence-enabled indel scenarios. It requires the exact original FASTA and
adjacent FAI. No published target is used to fetch, select or accept a junction.

The validator retains the same regional records and reconstructs independently
for each selected scenario. No additional mapping, discovery or chromosome-wide
scan is performed. The original strict baseline and reports are preserved.
The original search limits and evidence thresholds are unchanged.

- Each exact complete-chain cut pair is a node. Connect pairs only when they
  occur as alternatives of the same observed overlapping transition. Connected
  components are conservative ambiguity groups, **not inferred biological
  events**. Transitive co-alternatives can include distinct events; nearby
  coordinates alone do not link components.
- Graph admission is limited to exact sequence-supported groups with exactly
  one positive overlapping transition. Multiple-overlap groups may contribute
  ambiguity information but not recovered support. This avoids combining
  marginal choices from a read into an unverified joint chain.
- Select at most one pair per component. Each recovered read key can support
  only one selected pair. Combine original strict support and recovered
  support by actual RG/name set union, checking the original minimum variant
  support. Strict and recovered support are recorded separately. Strict keys
  have not been independently sequence-verified by the overlap audit.
- Preserve all original strict accepted variant edges. If a component contains
  a single strict accepted pair, only that position may receive recovered
  support. If it contains multiple strict accepted pairs, withhold additional
  support for that component. Strict pairs outside a component are not
  geometrically clustered or shifted.
- Rebuild the regional segment partition, exact matched-block depth and
  reference-edge support from the actual original records. Add only a
  single-transition graph constraint for each admitted recovered read key.
  Never infer a new multi-transition bridge. The selected cut resolves the
  overlapping query spans to a zero-length gap; the original negative overlap
  is not treated as an insertion. No dosage is fitted.
- Use identical circular and exposed-port open-walk search limits. The added
  cuts may subdivide a formerly single fragment, changing bounded search or
  strict bridge availability even though the original variant edges remain.
  An architecture not re-observed is not proof of biological absence. The
  open walks are not evidence of physical linear chromosome localization.

## Scenario design

Every eligible pair is evaluated in a single-component scenario. For two or
more active components, all full-component joint combinations are explored
only when the product of eligible positions is at most 32. Otherwise evaluate
one deterministic reference example (highest support union, coordinate
tie-break) plus each one-factor substitution relative to that example.
Each position occurs in at least one joint example. These are sensitivity
examples, **not a ranking or exhaustive joint search**. Subsets of multiple
but not all active components are not enumerated. Stop before graph generation
if more than 128 scenarios would be required per budget.

## Run

```bash
python -m validation.validate_ambiguity_graph \
    --bam /path/to/original.bam \
    --bundle /path/to/original_exact_bundle.zip \
    --overlap-bundle /path/to/overlap_validation.zip \
    --terminal-bundle /path/to/sequence_anchor_validation.zip \
    --indel-bundle /path/to/indel_anchor_validation.zip \
    --reference /path/to/original.fa \
    --reference-sha256 ORIGINAL_FASTA_SHA256 \
    --budgets 2 \
    --out /path/to/new_output_directory \
    --confirm-bam
```

All prior saved scenario tables must replay even when graph generation is
requested only for budget 2. Optionally request 0 1 2 3 for sensitivity.
A re-zipped terminal archive can have a different byte digest; all original
terminal manifests and tables must replay and both digests are recorded.
Original exact and overlap archives remain byte-identity checked.

## Outputs

- `manifest.json`: replay and source identities, strict baseline summary,
  original search bounds and completeness of each scenario design.
- `strict_reconstruction.json`, `strict_topology.json`: unchanged original
  structural baseline and separately replayed open search.
- `scenarios.tsv`: graph inventory, selected/new variant support, candidate
  counts, exact cross-graph geometry comparisons and search status.
- `indel_Nbp/components.json`: component membership, eligible alternatives,
  distinct recovered audit IDs and strict/union support.
- `indel_Nbp/Axxx/selection.json`: selected pairs (including strict/recovered
  support separately), how many explored candidates use selected/new links.
- `reconstruction.json` and `topology.json` under each scenario: complete
  conditional reports with graph, candidate, chain and search information.

Cross-graph architectures are compared by exact coordinate/orientation paths,
merging contiguous reference spans and canonicalizing reversal/rotation for
circles. Graph-local candidate IDs are not equated across graph partitions.
Counts of new/re-observed architectures refer only to explored sets, not
calibrated biological truth. Raw read names and sequences are not exported.
