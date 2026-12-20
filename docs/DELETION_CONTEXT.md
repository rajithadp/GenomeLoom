# Bounded deletion context assessment (experimental)

The internal CIGAR audit inventories exact deletion intervals separately from
the split-alignment graph. Nearby start/end representations may belong to a
single event, but exact support counts may overlap and nearby events can be
distinct. In addition, a recurrent deletion can coexist with continuous
reference-spanning alignments. This assessment preserves these distinctions.

## Run

Use the original indexed BAM, original exact breakpoint or dosage validation
archive, and the saved **cigar_event_evidence.json** from the prior internal
CIGAR validation for the same sample.

```bash
python -m validation.validate_deletion_context \
    --bam /path/to/original.bam \
    --bundle /path/to/breakpoint_or_dosage_validation.zip \
    --cigar-report /path/to/cigar_event_evidence.json \
    --out /path/to/new_output_directory \
    --tolerances 0 2 5 10 20 \
    --confirm-bam
```

The exact old graph/candidates and every field of the original CIGAR audit must
replay on the same declared-region fetch. The archive checksum is checked
against the CIGAR report. No new reference assembly, realignment, whole-genome
scan, threshold changes or candidate search is introduced. Mount-specific
paths and stamps can differ from the saved reports; current inputs must remain
unchanged throughout the audit. Sample/reference identity remains user-declared.

## Method

1. Retain the original anchored deletion observations (all exact groups,
   including singletons). No insertion is converted into a deletion edge.
2. Explore independently specified endpoint tolerances, default 0, 2, 5, 10,
   and 20 bp. The existing deterministic clustering rule preserves both
   oriented endpoint identities and declared regions, bounds the span at
   both endpoints, and chooses the strongest observed pair as representative.
   There is no transitive chaining past the tolerance. Group membership may
   vary across tolerances; groups are hypotheses, not established SV alleles.
3. Union actual distinct read keys from the member pairs; the sum of member
   counts is also retained for transparency, but never used as group support.
   A key can contribute to multiple different groups, so do not sum group
   counts as independent molecules or read totals.
4. For groups meeting the original distinct-read threshold, assess continuous
   reference-spanning support. One matched alignment block (from M, = or X
   CIGAR operations) must span the earliest member start through the latest
   member end, plus the original anchor at both sides. A block spanning only
   the representative is insufficient. Neither disjoint blocks nor two
   different records can be combined to manufacture spanning evidence.
   The same record eligibility, duplicate and blocked-key rules as the
   CIGAR channel apply. Local spanning is not verified sequence identity.
5. Partition informative read keys into deletion-only, reference-only, or
   both. The conditional deletion-only fraction is deletion-only divided by
   deletion-only plus reference-only, excluding mixed keys. It is unavailable
   if this denominator is zero. Read keys with neither observation are
   uninformative. This fraction is **not allele frequency**, absolute CN,
   tumour purity, a p-value or a physical topology classification.
6. List compatible original exact split-junction pairs (accepted and
   below-threshold) for assessed groups when adding their endpoints would
   remain within both full cluster spans. This is coordinate compatibility
   only. The original CIGAR and split read support channels stay separate.

Groups below the original support threshold are retained but are not given a
reference assessment or a conditional deletion-only fraction. The alternative
only threshold field is descriptive; the audit does not select variants or
modify the graph.

## Outputs

- `summary.tsv`: per-tolerance exact and grouped inventories, recurrent groups,
  grouped recurrent counts, mixed read-key evidence and split compatibility.
- `context_*bp.json`: all cluster members, read-key partition, model settings,
  scope and source fingerprints.
- `groups_*bp.tsv`: tabular group evidence, intervals and provenance.

Cross-sample coordinate similarity should not be interpreted as confirmation
that an event is somatic, artifactual or ecDNA-specific. Different sequencing
depth, read length, amplification context and alignment representation can
affect counts. Repeated coordinates require inspection, not automatic exclusion.

This module is a diagnostic precursor to unified evidence reconstruction.
All existing circles, open architectures and dosage calculations remain
unchanged. No biological validation is implied.
