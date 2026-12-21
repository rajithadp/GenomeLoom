# Terminal-anchor evidence audit (experimental)

The production graph, read filters, region selection and candidate search
remain unchanged. This audit explains loss of short-overlap split evidence
and asks whether particular cut positions can preserve the required anchor
even when the previous **all-cuts** rule rejects the whole overlap.

## Run

Use the original indexed BAM, its original exact regional report bundle,
and the two-sample overlap validation archive (ZIP content; either `.zip`
or `.bundle` is suitable).

```bash
python -m validation.validate_terminal_anchors \
    --bam /path/to/original.bam \
    --bundle /path/to/original_validation.zip \
    --overlap-bundle /path/to/overlap_validation.zip \
    --out /path/to/new_output_directory \
    --confirm-bam
```

The original 20 bp reference anchor and zero breakpoint clustering must
match the saved baseline. The script replays the strict graph, original
candidate search and exact read-key support. It also reproduces all four
saved overlap scenario summaries and every row of their observations,
raw-pair, family and compatible-pair tables. Header, source byte sizes,
archive hashes and input stat stability are checked; they do not prove
whole-BAM byte identity.

## Method and interpretation

1. Collect only original strict query-order/gap failure groups, with the
   same anonymous read identifiers as the saved overlap audit. The
   original read-quality, length, indel, ambiguity, complete actual SA
   geometry, gap and primary limits still apply.
2. Inventory **every** adjacent positive overlap in these groups, even if
   it ultimately fails. Report terminal ungapped M/=/X run lengths and
   the first subsequent CIGAR operation and length on both read-facing
   ends. Its direction is corrected for reverse alignments.
3. At a fixed maximal 10 bp overlap, evaluate 5, 10, 15 and 20 bp
   anchors. The previous all-cuts rule is replayed for comparison. The
   cut-specific rule enumerates all correlated cut alternatives; trim
   each alignment by the required number of query columns. A cut survives
   only if both retained terminal ungapped anchors are long enough, both
   records retain minimum aligned length, and its endpoints stay in the
   declared regions. If a locally feasible cut could be reference-
   contiguous or outside the regions, reject that group rather than
   selecting favourable alternatives.
4. A forward and reverse dynamic program on consecutive cut choices
   checks that each reported cut extends to some complete compatible
   read chain. It checks combined trimming at both ends of a middle
   record, the existing minimum aligned length and retained query
   span. Hypotheses from different alternatives may be mutually
   incompatible; the tool never combines them into a chosen read walk.
   Every success under the previous all-cuts rule must reproduce its
   full cut set. Due to the fail-closed region/reference check, group
   counts need not be monotonic when the anchor is reduced.
5. Distinct read keys are unioned per exact compatible alternative and
   family (identical full sets of correlated pairs). A key can appear
   in multiple rows: do not sum alternative or family support. The
   union with strict exact support is hypothetical; it is not a new
   accepted junction.

A 20 bp partial-cut result does **not** lower the original production
anchor. The shorter-anchor scenarios are sensitivity checks, not new
recommended defaults. No published targets are used for selection.

## Optional sequence comparison

Supply the exact reference FASTA used for the alignment, pre-indexed
with its adjacent FAI. Verify the SHA-256 against the known original
reference checksum, not a checksum guessed from a file of unknown origin.

```bash
samtools faidx /path/to/original.fa

python -m validation.validate_terminal_anchors \
    --bam /path/to/original.bam \
    --bundle /path/to/original_validation.zip \
    --overlap-bundle /path/to/overlap_validation.zip \
    --reference /path/to/original.fa \
    --reference-sha256 ORIGINAL_REFERENCE_SHA256 \
    --out /path/to/new_output_directory \
    --confirm-bam
```

This optional mode checks the full FASTA digest, relevant contig lengths
and input stamps. It makes a second bounded pass through the original
BAM regions to compare only the observed terminal CIGAR columns of
interest. Stored SEQ is compared in reference orientation, including
reverse-strand records and soft/hard clipping. Duplicate conflicting
terminal sequence observations or missing sequence are unassessed.
For each feasible cut, the retained anchor's A/C/G/T matches, mismatches
and ambiguous columns are reported separately for both records. Raw
read names, sequences and reference sequences are not exported. Counts
are cut observations, not independent read support. No mismatch
threshold is imposed, no realignment is performed, and perfect anchors
do not establish microhomology, unique placement or a physical molecule.
Without a FASTA, sequence comparisons are null and only geometry is
assessed. A correct FASTA index and original-reference provenance
remain the operator's responsibility.

## Outputs

- `manifest.json`: hashes, settings, original graph, unchanged candidate
  count, reference comparison provenance if supplied and replay results.
- `terminal_context.tsv`: anonymous key, transition index, untrimmed
  observed pair, terminal CIGAR runs, next operations, mapping quality
  and all-cut/cut-specific group dispositions per anchor.
- `summary.tsv`: per-anchor comparison.
- `anchor_Nbp/observations.tsv`: correlated feasible alternatives,
  exact trimming amounts and optional per-anchor sequence counts.
- `anchor_Nbp/families.tsv`: recurring alternative families.
- `anchor_Nbp/pairs.tsv`: hypothetical exact compatible read-key
  unions with existing strict support.

Inspect chr6–chr16 and other groups after the audit by observed pair,
not by previously targeted audit-specific identifiers (those IDs were
assigned to a different focus set). Neither the HSR comparator nor the
ecDNA sample establishes per-candidate physical topology. Do not select
an anchor based only on agreement with a published structure.
