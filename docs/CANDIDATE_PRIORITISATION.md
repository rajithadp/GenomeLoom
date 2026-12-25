# Experimental candidate family review

The native reconstruction, reference-run enumeration, ambiguity graph
scenarios, and topology comparison are unchanged. This module is a read-only
review layer over their replayed reports. It does not create candidates,
change accepted read evidence, fit abundance, or choose an ecDNA/HSR class.

## Exact family identity

A reference run contains one or more oriented, adjacent reference atoms joined
**only** by explicitly declared reference edges. Each variant transition
(including a collinear variant) separates runs. A circular walk is rotated
after a variant transition and its run sequence is canonicalised across all
rotations and reverse-complement directions. An open walk is canonicalised
across its two directions only. The identity includes sample, assembly and
topology; exact run intervals, order, strand, transition types and repeated
occurrences are preserved. It is not a tolerance-based caller match or an
unordered breakpoint set. Two paths differing in a breakpoint coordinate,
order or repeat count may be different exact families. Graph-local candidate
IDs are retained in the observation table.

## Observation versus feasibility

For each family and each **distinct source graph digest** in the sample and
assembly, project its exact reference runs back onto declared atoms and
edges. This requires complete interval tiling, the specified reference and
variant transitions, exposed endpoints for open walks, atom repeat capacity
within the search bound, and primitive circular traversal. For each run
bound, the candidate is observed, structurally ineligible, excluded by a
declared bound, or feasible but not observed in an incomplete search layer.
A feasible family missing from a completed layer is a replay error.
The first failing structural reason is reported, not an exhaustive set of
all reasons. Graph digests can differ in local identifiers, chains or
partition; distinct digests are **not independent biological replicates**.
Repeated scenario/bound observations are not new reads.

## Review order and evidence

Separate review lists for each sample, assembly and topology use a transparent
lexicographic order (no trained model or fitted confidence score):
1. Observed in the original strict graph.
2. Number of distinct graph digests with at least one observation.
3. Minimum, across observations, of the weakest variant junction read-key
   count (larger first; missing last).
4. Minimum, across observations, of matched ordered graph constraints having
   more than one transition (larger first; missing last).
5. Fewer reference runs, then deterministic family ID.

The order is a **review heuristic**, not a claim that the first candidate is
biologically correct. It deliberately does not reward a lack of a full-lap
open competitor. Families observed only in an ambiguity scenario can still
be important. Inspect the underlying evidence and graph eligibility.

Per-observation fields include weakest variant support and original strict
support separately, variants with zero reported original strict support,
matched ordered-chain constraints, full-lap competitor status and counts,
unordered variant-multiplicity partners for circles, and whether a full-lap
open partner accounts for all matched circle constraints. Constraint counts
are not read counts; more transitions do not necessarily mean multiple
variant transitions. Support counts are not added between different junctions
or repeated scenarios.

No dosage is transferred from a different graph or inferred from read-key
counts. Dosage and physical localisation remain explicitly not assessed.
No absence in a partial search proves ecDNA or rules out an open architecture.

## Replay validation

Use the original saved ambiguity graph archive, the output directory from
`validation.validate_reference_run_search`, and the saved output directory
from `validation.validate_reference_run_topology`.

```bash
python -m validation.validate_candidate_prioritisation \
  --bundle ambiguity_graph_validation.zip \
  --reference-run-dir /path/to/reference_run/reports \
  --topology-dir /path/to/reference_run_topology/reports \
  --out /path/to/new/candidate_review/reports
```

This replays the prior graph and topology reports byte for byte, using all
previous run bounds. Every emitted candidate identity is also checked with an
independent variant-cut coordinate oracle. Every observed family is projected
back into its graph with exact traversal-token equality, and missing families
in completed eligible layers cause failure. The separate prior refinement
witness checks up to eight deterministically chosen families in each graph,
topology and projection-outcome stratum; this audit is explicitly sampled, not
an exhaustive independent oracle for all nonobserved family/graph pairs.
Observation and family/graph work caps fail the review without returning
partial results. No BAM or FASTA is fetched.

Output files:

- `manifest.json`: scope, digests, counts, audit checks and limitations.
- `families.tsv`: exact family identity, review tier, review order, and
  observed recurrence/support/ambiguity summaries.
- `bounds.tsv`: distinct-graph outcome counts for each family and run bound.
- `projections.tsv`: family-by-graph structural feasibility, maximum atom
  multiplicity if assessed, observed at any requested bound.
- `observations.tsv`: every observed graph-local candidate with scenario,
  search bound, support, chain and topology-comparison fields.

The TSV tables are separate from the native GenomeLoom report schema. They
are intentionally not yet exposed in the application GUI.
