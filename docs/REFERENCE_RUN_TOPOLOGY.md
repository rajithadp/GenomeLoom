# Experimental reference-run topology comparison

The reference-run engine enumerates graph walks after bounding variant
transitions rather than the number of reference atoms. This second, independent
report compares the emitted closed and exposed-port open walks from **the same
graph and declared run, repeat, candidate and expansion bounds**. It does not
replace the native comparison or change accepted evidence, discovery,
enumeration, candidate IDs, scores, thresholds or dosage fitting.

## What is compared?

A full-lap embedding is a contiguous window of an open walk that traverses
every oriented atom and declared junction of a primitive circular candidate,
**including the closing junction and return to the same oriented start atom**.
Circular rotations and reverse complements are equivalent, but the atom IDs,
directions and edge IDs must all agree. An edge adjacent to a fragment in the
reference is not inferred if it is missing from the graph. Every occurrence
remains explicit, including repeated atoms. A pair reports how many such
windows occur in the canonical open direction, plus one deterministic earliest
witness (1-based atom occurrence indexes, half-open path offsets in bp).
Overlapping windows need not be independent.

An example: a circular walk A → B → A is embedded in an open walk
X → A → B → A → Y only if the two transitions match the circle in order,
the second A has the same orientation as the first, and all edges exist.
An open walk X → A → B → Y lacks the closing edge; even if related, it is
not a full-lap witness.

Three evidence levels are reported separately for each explored circle:
- All variant **types** are present somewhere in an explored open walk.
- All variant **multiplicities** are present there (unordered).
- A complete ordered circular lap is present there.

Only the third is an exact traversal witness. An open walk can also contain
one lap without accounting for every ordered-chain match of the circle. The
report records shared, circular-only and open-only matched graph constraints
for each full-lap pair, and identifies embedding open walks compatible with
all matched circular constraints, only if the circle has at least one match.
These are graph constraints, not reads assigned to a molecule.

## Bounds and interpretation

A circle using k reference runs needs at least k+1 runs in an open walk to
contain its full lap. At least one atom must have remaining repeat capacity
since the returned start atom occurs again. These necessary conditions do not
guarantee flanking paths or exposed ends. The report distinguishes:
- positive structural embedding in the explored set;
- exclusion by these declared necessary bounds;
- no embedding in a complete bounded open inventory;
- no embedding found in a truncated/partial open inventory;
- comparison not assessed because its work limit was exceeded.

Circle-search completeness is likewise shown for each result. A deterministic
comparison guard limits estimated canonicalisation token work and unordered
variant comparisons; exceeding either does not silently return partial match
lists. The two comparison types have independent work caps. A null result
means not assessed; an empty list means no hit in the compared inventory.
Chain compatibility inherits the source report's separate work guard.

**None of these results establishes physical localisation.** An embedding is a
graph-level explanation consistent with the particular bounded open-walk
search, not proof of an HSR. Its absence is not proof of ecDNA, even when the
bounded search completes. An open walk need not be a whole chromosome or a
complete molecular reconstruction. No candidate abundance or calibrated
probability is inferred.

## Python API

```python
from genomeloom.reference_run_search import ReferenceRunLimits
from genomeloom.reference_run_topology import (
    reconstruct_and_compare_reference_runs,
    compare_reference_run_topologies,
)

source, comparison = reconstruct_and_compare_reference_runs(
    graph, ReferenceRunLimits(max_reference_runs=4), regions=regions,
)
# For an existing reference-run report (same region annotation input):
comparison = compare_reference_run_topologies(source, regions=regions)
```

The saved-report API replays the source report exactly before comparison,
including search limits and region annotations. Keep the source report and the
separate comparison; its graph and source-report SHA-256 digests are retained.
Neither is a replacement for the existing native report schema.

## Saved-data validation

Use the original saved ambiguity-graph ZIP and the output directory from
`validation.validate_reference_run_search`. This is a saved-data replay; no
BAM or reference FASTA is needed.

```bash
python -m validation.validate_reference_run_topology \
  --bundle ambiguity_graph_validation.zip \
  --reference-run-dir /path/to/previous/reference_run/reports \
  --run-bounds 4 6 8 \
  --out /path/to/new/reference_run_topology/reports
```

The validator checks the archive digest, strict and experimental source graph
and native topology replays, preserved strict junction support, exact previous
summary fields for all scenarios and run bounds, and the complete saved source
JSON for the representative reports. Other previous source candidate
inventories were not saved in full; their summary fields and bounds, not
candidate-by-candidate identity from a prior file, are checked. Independently
match all rotations of emitted circles (including reverse complements) against
open token sequences and audit variant multiplicities and ordered-chain
compatibility. The independent matcher has its own work cap; such a case is
explicitly not assessed, never a successful oracle comparison.

Outputs: `manifest.json`, `summary.tsv`, `circular_comparison.tsv`,
`full_lap_pairs.tsv`, and representative comparison JSON for strict and first
joint scenario per saved indel budget/run bound. Null TSV cells are not
assessed. Scenarios overlap in source evidence and are not independent
biological observations. No search truncation or comparison work limit can
establish an absence of an architecture.
