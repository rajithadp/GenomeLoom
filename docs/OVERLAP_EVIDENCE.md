# Short query-overlap evidence audit (experimental)

The strict regional graph engine is unchanged. This optional diagnostic asks
whether a strictly rejected read group would have geometrically compatible
split breakpoints if short overlapping query spans were partitioned. It never
selects a junction or changes a candidate. The original complete exact
regional graph, candidate search and distinct strict pair support are replayed
before the audit. No whole-genome scan or realignment is performed.

## Run

From the repository root, with the original indexed BAM and its saved exact
adaptive, breakpoint or dosage validation ZIP (including a ZIP renamed
`.bundle`):

```bash
python -m validation.validate_overlap_evidence \
  --bam /path/to/original.bam \
  --bundle /path/to/saved_validation.zip \
  --out /path/to/new_output_directory \
  --confirm-bam
```

The sample, assembly, regions, original evidence settings and search limits
come from the saved exact report. The output directory must not exist.
BAM header, BAM/BAI sizes, strict replay and input stat stability are checked;
these checks do not establish full BAM cryptographic identity. Only the
original declared regions are fetched once.

## Method

The observer collects only groups whose strict first failure was ambiguous
query order/gap. All earlier rejections (including unsupported CIGARs,
missing partners, structural indel limits, MAPQ, flags, conflicting duplicate
geometry and primary ambiguity) still apply. The experiment rechecks the
entire group, including later reciprocal SA links, increasing query start and
end, query-length consistency and the existing gap limit.

Four scenarios independently bound the maximum query overlap by 1, 2, 5 and
10 bp. Each overlap of length *n* admits *n+1* shared query boundaries, from
the later record's start to the earlier record's end (inclusive). Actual
CIGAR terminal M/=/X runs must be at least *n + reference_anchor* bases on
both sides. This guarantees all cuts are projectable through ungapped aligned
columns and preserve the declared terminal anchor. Worst-case simultaneous
trims preserve the original minimum aligned-base count for every record.
Possible cuts that leave the declared regions, or could represent contiguous
reference rather than a variant, cause conservative group rejection. No
insertion/deletion is traversed during cut projection; an indel near the cut
that prevents the anchor requirement causes rejection. Internal indels
elsewhere retain the original limit.

Coordinates are zero-based reference **boundaries**, with L/R denoting
lower/upper reference ends. An inward trim increments an L coordinate or
decrements an R coordinate. For cut offset *i*, trim *n-i* query columns from
the earlier record and *i* from the later. This retains the correlation
between the two coordinates; the cross-product of separate endpoint ranges
is not evidence. Both query directions yield the same set of oriented pairs.

The audit is **not sequence validation**. In particular M can include
mismatches and X explicitly denotes a mismatch. Sequence identity, true
microhomology, placement in repetitive regions and biological correctness
are not established. Requiring all cuts to pass is deliberately conservative.

## Interpret results

- `manifest.json`: scope, settings, original graph hash, unchanged candidate
  count and replay status.
- `summary.tsv`: per-bound dispositions and counts.
- `overlap_Nbp/observations.tsv`: anonymous read key and transition index,
  raw observed pair, query cut limits and ordered correlated alternatives.
- `observed_pairs.tsv`: raw alignment-end pairs and distinct overlapping read
  keys (raw pairs need not themselves be compatible with a single cut).
- `correlated_families.tsv`: family of identical sets of correlated
  alternatives, distinct read-key union and original support-threshold test.
  Families that share only some alternatives intentionally remain separate.
- `compatible_pairs.tsv`: exact possible pair, overlap-compatible distinct
  read keys, existing strict exact support and hypothetical union. A single
  read can support several alternative pairs; **never sum those rows**.
  Threshold flags are diagnostic only. They are not new accepted junctions.
  Similarly a read may contribute to several transitions/families.

Only overlap transitions are inventoried; this is not a full reconstruction
of all transitions from a rescued group. The original graph is unaffected.
Compare both COLO320DM and GBM39HSR before developing an opt-in graph mode.
The HSR sample is a comparator, not a proven negative for every circular
architecture. No caller or publication is used as a discovery target.
