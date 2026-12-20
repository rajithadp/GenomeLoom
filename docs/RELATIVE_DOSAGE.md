# Matched-filter relative dosage evidence (experimental)

The regional structural evidence report's segment_depth deliberately counts
eligible detailed alignment-record bases, including some supplementary records.
It has additional structural filters. In contrast, the whole-genome discovery
baseline is calculated with primary-alignment-only samtools bedcov.
Their ratio is not a matched-filter dosage measure.

This update independently measures primary matched alignment bases for **every
graph segment** on the exact same BAM/BAI snapshot as the discovery baseline.
It uses the same MAPQ threshold, exclusion flags, deletion/skip handling and
coverage primitive as that discovery: bedcov -Q 20 -G 0xf04 -j -X. Source
file stamps, header hash, coverage tool versions, exact discovery window
inventory and median are checked. The original structural graph, filters,
candidate geometry, IDs and default breakpoint tolerance do not change.

## Quantities and interpretation

For segment s, let B_s be its primary matched alignment base count, and
L_s its length. Define D_s = B_s/L_s. Divide D_s by the discovery median
of complete 100 kb autosomal primary-depth windows, D_0, to get a relative
depth R_s = D_s/D_0. The report retains the original base counts, lengths,
depths and relative values without integer copy-number rounding.

Under a conditional model in which depth is proportional to dosage on a shared
scale, and all measured signal is available to one candidate, a path using
segment s a total of m_s times has a descriptive depth-equivalent ceiling
min_s(R_s / m_s). This is in **baseline-depth equivalents**, not copies
of a DNA molecule. It is not a statistical confidence bound, model fit or
inferred abundance. Open and circular paths use exactly the same computation.
The candidate inventory and chain assignments remain separate from this
calculation; no paths are excluded or ranked by these values.

By default, segments shorter than 1,000 bp are excluded from ceilings but
their measured depth is retained. The minimum length is an explicit opt-in
analysis setting, not a biologically calibrated error threshold. Segments
outside the declared autosomal baseline and zero-baseline normalization are
explicitly unassessed. A candidate with any unavailable segment values has
partial or unavailable coverage assessment.

There is no GC/mappability, purity/ploidy, sequencing bias or background
correction. The autosomal median is not assumed to be a diploid reference in
a cancer genome. Variant support counts are not converted into junction CN.
Physical localisation and absolute copy number are always not assessed.

## User interface

After **Automatic analysis (GenomeLoom)**, expand **Relative dosage evidence**,
then click **Measure relative dosage**. The existing discovery snapshot is
reused without another genome-wide scan. Inspect/download the matched-filter
segment data and conditional circular/open candidate ceilings. This is separate
from the Genome Viewer, external callers and original graph evidence. It
requires the original indexed local BAM to remain available.

## Live validation

The validator uses the saved **0 bp exact-mode report** in a breakpoint ZIP.
It verifies the regional graph/evidence and circular candidates against the
same BAM header and exact replay, allowing a different mounted input pathname.
It then runs a fresh primary-depth discovery baseline on that same live BAM
and independently measures and audits matched primary alignment bases per
segment using CIGAR clipping. It checks relative-depth and conditional ceiling
arithmetic and JSON roundtrip. No old structural-depth values are substituted.

```bash
python -m validation.validate_relative_dosage \
    --bam /path/to/COLO320DM_hg19.bam \
    --bundle /path/to/COLO320DM_breakpoint_validation.zip \
    --confirm-bam \
    --out /path/to/new_output_directory
```

Repeat for GBM39HSR. The result directory includes the fresh discovery,
reconstruction, primary measurements and relative dosage JSON. These are
software/measurement checks, not absolute copy-number truth or biological
validation. A header or graph/evidence mismatch fails closed; do not disable
those checks to join a baseline from a different alignment. Live biological
data measurements must be performed on the user's actual saved BAMs.
