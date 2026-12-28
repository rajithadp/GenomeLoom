# Exact circular architecture aliases (experimental)

The development simulation panel demonstrated that perfect candidate availability
does not ensure unique structural inference. The duplicated structure and
mixed-circle samples admitted multiple combinations with indistinguishable
local depth profiles. An audit of retained reads found only single-transition
chains. This motivates an explicit finite structural ambiguity report.

For one **replayed graph** at a time, encode each emitted circular traversal by
its raw integer occurrences of **every** graph segment and junction, including
reference junctions. No coverage filtering, proportional rescaling, coordinate
tolerance, or orientation/order equivalence is inferred from this vector.
Different ordered paths can have the same counts. For each target, record:

- Another candidate with the same vector (one unordered witness).
- A positive integer multiple of another candidate.
- A sum of two distinct candidate vectors with positive integer coefficients.

Each component coefficient is bounded at 3. The audit compares exact integer
counts, never fitting read depth or treating observed support counts as copy
numbers. For each witness, report the target-only and component-union-only
retained chain IDs. A chain compatible with any component belongs to that
union, without counting read keys twice or assigning reads to molecules.
Identical compatibility unions are indistinguishable *for that binary
summary*, not necessarily for other read-level data or distributions. A
different union is a distinguishing observation, not an absolute exclusion
of either structural hypothesis. No chains or an unassessed chain comparison
remain explicit, not treated as an assessed empty union.

This audit deliberately does not choose a parsimonious mixture, change
prioritisation, fit abundance, use truth, or classify physical localisation.
Integer alias witnesses are sufficient examples of summary ambiguity, not an
exhaustive test for real-valued mixture identifiability. The search does not
compare two-component sums against other two-component sums, consider >2
components, join distinct graph hypotheses, or compare open architectures.
An absent witness cannot establish uniqueness. Source search truncation,
audit work and relation limits, no candidates, and no discovery are separate
statuses. The audit itself uses a 20-million vector-operation estimate and
at most 5,000 reported relations per graph, with explicit work or truncation
status rather than claiming completeness beyond these bounds.

## Saved development panel replay

Use the outputs of `validation.validate_joint_overlap_ports run`. The
validation command checks saved manifests and scenario digests, independently
reconstructs every searched source graph with the original limits, and
verifies each reported relation using the actual ordered fragment lists and
chain compatibility sets. It never opens the BAM or simulation truth.

```bash
WORK="$HOME/genomeloom_validation/independent_sim_v1_A7AV1l"
python -m validation.validate_architecture_identifiability \
    --results "$WORK/joint_overlap_ports_v1" \
    --out "$WORK/architecture_identifiability_v1"
```

Output includes per-scenario JSON (full vector and chain inventory),
`summary.tsv`, `relations.tsv`, and source manifest hashes. Output
directory must not exist. Replays and witnesses are checked in automated
tests against constructed graph examples including a chain spanning two
transitions that distinguishes a composite from its component union. The
tests also cover a brute-force exact-integer relation oracle, missing chain
evidence status, work limits, truncated search and changed input digests.

This is a post-pilot development comparison, not a held-out reconstruction
accuracy validation or an assertion that any components coexist physically.
