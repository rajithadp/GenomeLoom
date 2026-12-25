# Structural compatibility under shared depth constraints (experimental)

This is a saved-report analysis, not a new caller, classifier or BAM evidence
rule. It combines the existing circular/open family inventory, fixed live
relative-depth atoms and accepted variant/ordered-chain compatibility in
**each graph scenario and reference-run bound separately**.

## Model

Let `x_f` be a nonnegative conditional relative coefficient of family `f`.
The assessed atom multiplicity matrix `A`, observed relative depths `d`,
and atom lengths `L` are the same as in the joint family dosage analysis.
Only the original assessed autosomal atoms (minimum 1 kb) constrain the model;
partial and unassessed families retain explicit assessment statuses.

1. Find the maximum allocated relative-depth-bp mass `D* = max Lᵀ A x`
   with `Ax ≤ d`. Retain a declared fraction of this maximum (the previous
   joint dosage fraction, normally 0.99).
2. For every accepted variant junction and every exactly comparable ordered
   chain, construct a binary row `h_i`: a family either contains the junction
   or admits the entire ordered chain, or it does not. Repeated occurrences,
   repeated chain embeddings and read-key counts do not multiply its
   coefficient.
3. Compute each standalone ceiling `u_i = max h_iᵀ x` using only the
   depth caps. Identical compatible assessed-family sets share a constraint
   in the objective; their evidence rows are preserved separately. Missing,
   unmatched, unassessed and zero/numerically small ceilings (at most
   1e-6 times the largest assessed relative depth) are explicitly excluded,
   not treated as evidence of absence.
4. Among allocations retaining the depth floor, maximize the common fraction
   `t`, subject to `h_iᵀ x ≥ t u_i` for every included distinct row
   and `0 ≤ t ≤ 1`. This is a relative compatibility-capacity trade-off,
   not the proportion of reads explained. A low score can reflect mutually
   competing families, a restrictive depth floor, a partial atom universe,
   or missing candidates.
5. Calculate compatible coefficient ranges and pooled circular/open allocated
   mass ranges before and after imposing the structural floor (default
   0.99 of the common optimum). Report exact profile groups with the same
   topology, assessed atom multiplicities and binary compatibility signature.
   Within a group, member coefficients are not independently identifiable.
   Individual and group ranges are skipped beyond 120 assessed groups;
   the evidence and pooled topology ranges remain available. No objective
   means no structural-conditioned score or ranges.

Read-key counts, including strict and recovered union-support counts, remain
descriptive. Distinct junction and chain rows can involve the same reads;
the model does not assume independence, calibrate likelihoods or fit read
counts as molecule abundances. Repeated paths with the same depth and
compatibility signature remain ambiguous. No new junctions, chains, thresholds,
family rankings or candidate geometries are created.

The current COLO320DM and GBM39HSR saved graph inventories contain only
single-transition ordered chains. They therefore do not demonstrate recovery
of real multi-transition read chains. Synthetic tests exercise multi-transition
matching separately.

## Run

Use the saved ambiguity-graph ZIP, reference-run and topology validation
directories, candidate review directory, family dosage plan, two original
relative-dosage archives, the live family dosage ZIP and the prior joint
family dosage report directory. Use a new output directory. See
`python -m validation.validate_family_structural_dosage --help` for arguments.
No additional BAM fetch or reference download is required.

The validator replays the saved review and checks its files, replays the
previous live-derived atom/profile tables and original segment sums, checks
the prior joint depth objective and pooled ranges, and compares exact
junction/chain compatibility with independent raw-token matching.
A separate ungrouped LP (HiGHS IPM) independently checks all standalone
ceilings, common objectives, assessed evidence and topology endpoints,
every group membership and feasible example allocation, and a deterministic
stratified sample of group/member endpoints. The production LP computes all
group ranges within its declared work bound. This is saved BAM-derived depth
replay, not new measurement from the BAM.

## Outputs

- `manifest.json`: source hashes, settings, counts, independent replay status.
- `summary.tsv`: per-layer depth floor, common optimum and range status.
- `constraints.tsv`: all variant/chain evidence, compatibility, excluded-row
  reasons, standalone ceilings and conditional ranges.
- `topology_ranges.tsv`: depth-only and structural-conditioned pooled mass
  and fractions, with a fixed sample denominator.
- `structural_groups.tsv`, `structural_families.tsv`: exact profile membership
  and conditional coefficient ranges where computed.
- `measured_atoms.tsv`, `example_atom_allocations.tsv`: fixed observed depth
  universe and one feasible illustrative allocation (not unique).

All results are conditioned on the emitted candidate inventory and assessed
atoms; truncated searches do not establish absence. Neither model mass nor
common score measures diagnostic accuracy, absolute copy number, ecDNA
abundance, biological ground truth, or physical localisation.
