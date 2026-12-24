# Experimental indel-aware terminal-anchor evidence

## Purpose

This read-only validation extends the existing terminal-anchor audit to small
internal insertions and deletions. It is not a new caller, realignment method,
or biological ecDNA/HSR classifier. It uses no external breakpoint targets.
The existing graph, candidates and dosage outputs are unchanged.

The four declared scenarios retain **20 aligned query/reference columns per
anchor** and permit a total of 0, 1, 2 or 3 bp of internal I+D per anchor.
Insertions and deletions do not count as aligned columns. A cut can only trim
through the original terminal contiguous aligned run and must retain an aligned
base at the breakpoint; it cannot trim into or across an indel. An indel is only
crossed while extending the retained anchor inward along the existing CIGAR.
The window ends at the twentieth aligned column. Consequently these are
original-path, cut-specific alternatives, not estimates of optimal realignment.

All previous eligibility rules, reciprocal actual SA geometry, original
query-length agreement, primary requirement, maximum overlap (10 bp), query-gap
bound, allowed region and minimum retained alignment length remain fixed.
For every cut we check the retained query span after both neighboring trims.
A complete chain must exist for all reported compatible cuts. As before, if
a locally feasible cut is reference-contiguous or outside the declared regions,
the geometry group is withheld rather than selecting a favorable alternative.
The corresponding sequence pass can withhold additional choices, but may
never admit a group that failed geometry. Counts need not increase monotonically.

Reference and BAM SEQ are compared directly in stored reference orientation,
including reverse alignments and hard/soft clips. Ambiguous bases and mismatches
are reported separately; a sequence-exact anchor has 20 matching aligned columns,
not necessarily zero I/D. A complete-chain exact choice must extend to a chain
with exact anchors at every **overlapping transition** under the same budget.
Nonoverlapping transitions still satisfy the existing geometric chain rules;
their sequence is not asserted exact. No raw read names, nucleotide strings or
inferred insertion sequence are exported.

## Reproducible validation

Use the same indexed BAM, original exact baseline bundle, saved four-scenario
overlap bundle, saved sequence-enabled terminal anchor bundle, and original
FASTA with adjacent FAI.

```bash
python -m validation.validate_indel_anchors \
    --bam /path/to/sample.bam \
    --bundle /path/to/original_exact_bundle.zip \
    --overlap-bundle /path/to/overlap_validation.zip \
    --terminal-bundle /path/to/sequence_anchor_validation.zip \
    --reference /path/to/original.fa \
    --reference-sha256 ORIGINAL_FASTA_SHA256 \
    --out /path/to/new_output_directory \
    --confirm-bam
```

The validator replays the original strict graph and all four saved overlap
scenarios, checks reference provenance, and compares all prior sequence-enabled
terminal anchor summaries and tables. In the 0 bp indel scenario, each observed
cut and per-anchor nucleotide count must exactly equal the original 20 bp audit.
The four new scenarios operate on the same captured query-failure groups
and actual BAM/FASTA columns; the original declared regions are fetched once
for the graph replay and once for the sequence comparison.

## Outputs

- `manifest.json`: source identities, settings, scope and replay status.
- `summary.tsv`: geometry groups; exact complete-chain groups; read keys with
  indel-using cuts; recurrent exact pairs; interchromosomal pairs; changes
  relative to the zero-budget cut inventory.
- `indel_{0,1,2,3}bp/observations.tsv`: correlated cuts, geometry and
  sequence counts, retained query/reference span and complete-chain exact flag.
- `indel_{0,1,2,3}bp/families.tsv`: read-key counts for sets of correlated
  alternatives, separately for geometry and exact complete-chain support.
- `indel_{0,1,2,3}bp/pairs.tsv`: distinct read-key support per pair; original
  strict read-key count is shown separately, not treated as sequence-verified.

Pair hypotheses and families reuse read keys and are not additive. A recurrent
pair means meeting the original minimum evidence count, not a new accepted edge.
A read key with a new cut is not necessarily a newly compatible read group.
Even exact aligned columns do not prove a uniquely positioned breakpoint,
independent molecules, physical circularity or biological accuracy.
