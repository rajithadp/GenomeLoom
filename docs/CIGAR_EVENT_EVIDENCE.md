# Internal CIGAR event evidence (experimental)

GenomeLoom's existing regional reconstruction derives variant edges from
reciprocally linked actual split alignments. Its conservative internal-indel
gate rejects entire records for chain and reference-edge evidence. The internal
CIGAR event audit exposes a separate evidence channel instead of increasing
that gate globally.

The extractors do **not** add events to the graph, modify existing read
constraints, infer an ecDNA/HSR class, or change any normal user workflow.

## Run on a previously validated indexed BAM

From the repository root in the GenomeLoom environment:

```bash
python -m validation.validate_cigar_event_evidence \
    --bam /path/to/original.bam \
    --bundle /path/to/breakpoint_or_dosage_validation.zip \
    --out /path/to/new_output_directory \
    --confirm-bam
```

The original exact report determines the sample, declared reference assembly,
regions, all split reconstruction settings and candidate search limits.
The caller confirms sample/reference pairing. A single bounded regional fetch
is reused for both channels. The BAM header fingerprint and saved exact graph
and candidates must replay, and the BAM/index and archive must remain unchanged
during the audit. Mount-specific file stamps can differ from the saved report.
The original graph must remain identical after event extraction.

By default, the minimum I/D size is the saved maximum allowed internal indel
plus one (51 bp for the current 50 bp baseline). The audit can receive a different
minimum via `--min-event-bp`, without changing the existing graph settings.
The saved reference-anchor size (20 aligned bases in the current runs) and
minimum variant read-key count are used for both event kinds.

## Evidence semantics

- A literal internal D operation consumes reference bases. Its exact observed
  half-open deletion interval has oriented boundaries `(chrom,start0,R)`
  and `(chrom,end0,L)` in GenomeLoom's reference-end convention.
- A literal internal I operation consumes query bases but not reference bases.
  Its reference site is `start0 == end0`. It is stored as site plus length
  only: we do not compare inserted sequences or invent a novel-sequence node.
- Both events require immediately flanking aligned-base runs (M, =, X), with
  the required anchors lying within the same selected region. These are
  alignment anchors, not independently verified exact matching sequences.
  Adjacent I/D operations without intervening anchors are rejected rather than
  interpreted as isolated events. N/P and terminal indels unsupported by the
  existing actual-record parser are not recovered in this version.
- Only detailed records passing the original mapping/length and flag checks
  are eligible. Blocked read keys and conflicting duplicate geometries are
  excluded. Local CIGAR events do not need complete SA chains; no event is
  ever constructed from a condensed SA summary. Read keys with records failing
  the split structural gate can contribute local CIGAR evidence, which is
  counted separately. The audit does not relax that gate for the split channel.
- Counts deduplicate (read group, read name) per exact event; these are not
  independent biological molecules. Primary and supplementary support subsets
  can overlap. Exact deletion coordinates can differ between representations of
  the same event, and same-length insertions at one site can be different alleles.
- Exact split-link matches compare both oriented boundaries against accepted
  **and** below-threshold split observations. The channels retain separate
  counts: their support must not be added, since read keys may overlap.
  No breakpoint clustering or sequence-based normalization is done here.
- Ordered deletion patterns retain the eligible D events in the original-read
  direction **within one detailed record**. Reverse records reverse event
  order. The patterns do not imply uninterrupted graph walks, and may omit
  insertions/other events. No patterns are assembled across disjoint records.

## Outputs and interpretation

- `cigar_event_evidence.json`: settings, counts, exact event groups, same-record
  deletion patterns, source fingerprints and unchanged-graph replay.
- `events.tsv`: per-group geometry, separate support and exact split match status.
- `summary.tsv`: sample-level totals, including same-record multiple deletion
  support and recurrent deletions not observed in the exact split channel.

A group meeting the channel's distinct read-key threshold is recurrent **in
these alignments**, not a confirmed somatic SV. In particular, a recurrent
deletion alone is not evidence that the molecule is circular. The next step,
if justified by real-sample evidence, is a separately validated graph
integration rule with nonduplicated support and explicit uncertainty.
