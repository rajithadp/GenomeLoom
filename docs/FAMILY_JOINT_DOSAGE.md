# Experimental joint architecture-family relative dosage

This offline validation layer follows the independent architecture-family
review and live interval dosage validation. It does not change the app,
graph reconstruction, read evidence, family ranking, or physical classifier.

## Separate structural hypotheses and a fixed depth universe

Each sample, graph SHA-256, scenario and maximum reference-run bound defines
one independently bounded search layer. Admit **only** the exact family IDs
actually emitted in that layer. Do not mix candidates from alternative
breakpoint graphs, add feasible-but-unobserved candidates, pool across run
bounds, or treat repeated graph scenarios as biological replicates. Preserve
both circular and exposed-port open search statuses; a truncated inventory
may omit competing paths. An empty layer or zero allocation does not establish
absence.

Use the sample-wide disjoint atoms from the live family dosage archive
(including the original measured graph segments' endpoints), exactly as
measured. Use atoms at least 1,000 bp long, in the autosomes with a positive
original matched-primary depth baseline. Smaller atoms remain available as
counts but **not** as capacity constraints or allocation mass. This is a fixed
atomic model, not the earlier per-family maximal-interval model: subdividing
intervals can expose local depth bottlenecks or exclude short atoms, so the
assessment statuses and numerical ceilings are not interchangeable. Include
measured eligible atoms outside all candidate paths, and keep the same
denominator across all graph layers and all model modes in a sample. No
proportional splitting, depth imputation, background subtraction, or new
BAM access is performed.

For atom i, let L_i be its length, d_i its matched-primary mean depth divided
by the same original autosomal baseline, and A_ij the number of occurrences
of that atom in emitted architecture family j. All traversals must tile the
atoms exactly, including excluded atoms. The nonnegative coefficient x_j is
in baseline-depth equivalents; fit the conditional linear capacity problem:

    maximize sum_i L_i * (A*x)_i
    subject to A*x <= d and x >= 0

A coefficient is not a copy number, molecule count, or fitted biological
abundance. The objective is allocated relative-depth-bp mass, not fraction
of tumor ecDNA or a probability of correct topology. The denominator is all
assessed atom mass, including reference-spanning background. Unallocated
signal is not estimated chromosomal background; missing structure and
nonuniform coverage can change the result. The sample-specific declared
region/atom universes differ; percentages are not biological cross-sample
abundance comparisons.

## Restricted models, joint model and ranges

Run circular-only, open-only and joint models on the same measured atoms.
Group identical assessed multiplicity vectors **within** each topology.
Across topologies retain separate variables even when the vectors are
identical. This permits testing the full allocation tradeoff rather than
arbitrarily assigning an indistinguishable column to one topology. Group
IDs are contextual within sample/scenario/run bound; full coordinate profile
IDs remain the prior exact IDs. Grouping by assessed atoms may join distinct
full coordinate profiles because short atoms were excluded.

Compute the maximum signal for each mode and one example allocation. Joint
optimum must be at least as large as either restricted optimum. For the joint
model restrict the feasible set to solutions allocating at least 99% of
the optimum by default (configurable from 90–100%). Compute minimum and
maximum circular and open **allocated signal contributions** independently.
The resulting extrema need not be attained together and are fractions of
total measured atom mass, not fractions of molecules. With no assessed
candidates, output explicit no-assessment status. With zero observed depth,
report zero conditional coefficients and unavailable denominator fractions.

Compute group coefficient-sum intervals for up to 120 topology-specific
measured groups per layer. For larger sets, report Not_computed_group_budget
and blank coefficient bounds, but still compute pooled topology ranges and
the example allocation. Identical columns within one group can exchange
their coefficients; each member has minimum zero if another member can
carry the full group sum, and maximum equal to the group maximum. A singleton
uses the group's minimum and maximum. Columns with no assessed atoms have
no bound and are excluded from allocation; explicitly mark Not_assessed.
Partial profiles remain conditional on assessed constraints only. These
are deterministic numerical feasible-set ranges, not confidence intervals.
A zero or broad range does not imply a family is biologically absent or
present. Rank/column redundancy is diagnostic, not an identification test
by itself. No fitting of read support/chain evidence or dosage-driven rank
changes is made in this module.

## Validate using saved live archive (no BAM or FASTA)

Install SciPy (the existing optional dosage dependency). Supply the original
ambiguity graph archive, saved reference-run and topology directories, saved
candidate review directory, unchanged family dosage plan, original dosage
archives and the complete two-sample live family dosage ZIP:

    python -m validation.validate_family_joint_dosage \
      --bundle ambiguity_graph_validation.zip \
      --reference-run-dir /path/to/reference_run/reports \
      --topology-dir /path/to/reference_run_topology/reports \
      --candidate-dir /path/to/candidate_review/reports \
      --plan /path/to/family_dosage_plan.json \
      --dosage-bundles COLO320DM_dosage_validation.zip GBM39HSR_dosage_validation.zip \
      --live-bundle family_dosage_live.zip \
      --out /path/to/new/family_joint_dosage/reports

Re-execute the prior candidate review and compare all files byte for byte,
then reproduce the original plan. Require the recorded live replay flags,
compare source headers/sizes, archive hashes, atom partition, and exact
original segment sums. Independently recreate all derived live dosage
tables and compare their bytes; the actual BAM CIGAR and autosomal-window
replay are recorded in the supplied archive, not rerun here. Live raw
counts are taken from the previously validated live output (no new full
file checksum or independently verified biological truth).

Independently calculate every full family atom column by raw run containment
on subintervals; verify length and multiplicity. For each distinct layer
family set, recompute ungrouped restricted and joint objectives and pooled
topology contribution extrema with HiGHS-IPM in original units, verify the
grouped example and all memberships, and check deterministic samples of
group and individual coefficient endpoints (up to four groups per
topology × singleton/shared stratum). Production HiGHS solves check
primal/dual feasibility and agreement for every computed endpoint.
Independent sampled range checks do not imply every endpoint has a second
solver check. Identical family sets can reuse the same mathematical fit
within a sample, without joining any layer's graph evidence.

## Outputs

- manifest.json: archive/plan identity, scope, atom/source replay, layer and
  range completeness, and independent optimization audit counts (per reported
  layer, including identical inventory reuses).
- measured_atoms.tsv: fixed depth universe and all exclusions.
- summary.tsv: each layer and mode, candidate counts, rank, allocated
  mass and fraction, search and range status.
- topology_ranges.tsv: pooled circular/open contributions for the joint model.
- joint_groups.tsv: example pooled coefficient, conditional bounds,
  assessed multiplicity vector (in assessed atom order of measured_atoms.tsv)
  and exact member IDs.
- joint_families.tsv: emitted family IDs, full profile IDs, atom assessment,
  traversal fraction assessed, and conditional coefficient bounds, with blank
  values when not computed/unassessed.
- example_atom_allocations.tsv: observed, allocated and residual depth
  in each restricted and joint example, not read assignments.

Only the observed bounded inventory is modeled. This does not resolve
physical ecDNA vs. HSR, reconstruct missing sequence, establish biological
accuracy, or estimate copy number or actual molecular abundance.
