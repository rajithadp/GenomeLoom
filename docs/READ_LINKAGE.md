# Experimental deletion-aware read linkage

This audit asks whether internal CIGAR deletions and local split transitions
can be ordered on the same retained read key. It is not a new caller, graph
builder, physical circle classifier or a revised production default.

The original regional builder rejects a complete read group when any record
contains an internal insertion or deletion above its original maximum internal
indel setting (50 bp in the current validation samples). The deletion audit,
however, retains individually anchored larger deletions. Under these settings
strict split-read and large-deletion support on the same read key are disjoint
by construction.

The experimental observer retains original SA validity independently of reduced
record geometry. It permits a larger indel only if it is an actual deletion
retained by the exact anchored CIGAR audit (including singletons); large
insertions, unanchored/out-of-region deletions and invalid/missing/conflicting
SA metadata still block the read. All other existing group requirements remain
unchanged: blocked keys, one primary, read length, reciprocal actual SA geometry,
complete partners, query order and gap. No SA-only records or invented sequence.

The report replays the prior graph, candidate output, exact CIGAR report,
saved deletion grouping and original strict split-support counts. It reports:

- Read-key disposition for recurrent deletion groups and mixed split/deletion
  support, including whether the split pair was already accepted by the baseline.
- Exact directed event sequences on a linked query, including reference/outside
  region split markers. Small or nonretained events are not represented;
  these are ordered observations, not full graph walks or inferred bridges.
  Reverse read order is retained, not collapsed across strands.
- Associations with unique read-key support and explicit before/after/both
  order counts. Repeated occurrences cannot inflate same-association support.
- Original strict, experimental deletion-aware and exact CIGAR support for
  observed split pairs; exact coordinate support union, not the sum of channels.
  Coordinate-near pairs are not pooled. A support union meeting the original
  threshold is only diagnostic, never an accepted new graph edge.

Grouping scenarios may produce different group memberships; compare them as
sensitivity analyses, not a basis for choosing a sample-label-dependent default.
The aggregate outputs do not export read names or CIGAR strings. Budgets fail
closed rather than silently truncating ordered patterns or associations.

## Replay

From the repository root, use the same indexed BAM and breakpoint/dosage archive
as before. Supply the saved two-sample CIGAR and deletion-context ZIP files without
extracting or renaming report members. The original bundle hash must match.
Output must not yet exist.

```bash
python -m validation.validate_read_linkage \
  --bam sample.bam --bundle original_breakpoint_validation.zip \
  --cigar-bundle cigar_event_evidence.zip \
  --context-bundle deletion_context.zip \
  --tolerances 0 2 5 10 20 --confirm-bam --out linkage_validation
```

All regional records are fetched once, not realigned. JSON reports, recurrent
group, association and split-pair TSVs, and a summary are written only after
the replay and source checks pass. No reconstruction settings or candidate
outputs are changed. This does not establish biological accuracy, somatic origin,
independent molecular abundance, or physical ecDNA/HSR classification.
