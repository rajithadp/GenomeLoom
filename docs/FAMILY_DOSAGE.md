# Experimental architecture-family relative dosage

The existing reconstruction, topology comparison and candidate family review
are unchanged. This optional layer annotates the reviewed families with
relative depth compatibility. It does **not** change their review order.

## Exact coordinate multiplicity profiles

Ignoring strand and order only for the depth model, sweep all run starts and
ends to obtain disjoint maximal intervals with constant positive traversal
multiplicity. Repeated and overlapping reference runs increase multiplicity;
adjacent intervals with identical multiplicity coalesce. Sum of
interval length × multiplicity must equal the family traversal length.

Different exact architecture families (including circular and open families)
can share the *same complete coordinate multiplicity profile*. They cannot be
separated by this depth-only model. Do not equate profile equivalence with
equivalence of ordered architecture, junctions or physical topology.

## Depth measurement and normalized capacity

Exactly the established relative-dosage primary matched-base filter is used:
`samtools bedcov -Q 20 -G 0xf04 -j -X`. Relative depth is the measured mean
over the interval divided by the median complete 100 kb autosomal window
depth. For interval multiplicity m, the conditional ceiling contribution is
relative mean depth / m. The profile's conditional single-profile ceiling is
the minimum over assessed intervals.

This is conditional on a common depth scale and all measured signal being
available to that single profile. It is not a statistical confidence bound,
absolute CN, purity/ploidy adjustment, fitted abundance, mixed-profile
allocation, or physical ecDNA classification. These intervals are *maximal
constant multiplicity intervals*, not the previous local graph segments; mean
depth can mask local bottlenecks, so the numbers must not be interpreted as
equivalent to or replacements for the graph-segment ceilings.

Intervals shorter than 1 kb, outside the autosomal baseline, with zero
baseline, or lacking an exact sum are explicitly unassessed. A numerical
zero is not missing. If at least one but not all intervals are assessed, the
ceiling is partial. Missing intervals are not dropped from coverage fractions.

### Saved-source assessment

Previously measured complete 100 kb (and final partial) autosomal windows and
original graph segment sums form exact additive interval constraints. A
measured interval [a,b) supplies D(b)-D(a), its integer matched-base count.
A target count can be calculated only if both endpoints belong to the same
connected component of these constraints on the same reference chromosome.
This permits exact addition or subtraction of measured sums. It never uses a
proportional fraction of a coarse interval's sum. Contradictory sums or
negative inferred subintervals are rejected. A disconnected endpoint is
unassessed even if the target interval is covered by a larger measured window.

Within each old dosage archive, exact report replay enforces compatible
graph, depth filter, discovery and original source stamps. Across the new
ambiguity graph and the old archive, require matching declared sample,
assembly, BAM header SHA-256 and BAM/BAI byte sizes, plus explicit confirmation
that they refer to the intended same source. Kaggle remounts may change
paths, device/inode and modification stamps. Header and sizes alone are **not**
a full file checksum; archived assessment is conditional on that declaration.

## Validate saved results (no BAM scan)

Use existing output folders from the reference-run, topology and candidate
prioritisation validators, the ambiguity archive and the original relative
dosage archives for both samples:

```bash
python -m validation.validate_family_dosage saved \
  --bundle ambiguity_graph_validation.zip \
  --reference-run-dir /path/to/reference_run/reports \
  --topology-dir /path/to/reference_run_topology/reports \
  --candidate-dir /path/to/candidate_prioritisation/reports \
  --dosage-bundles COLO320DM_dosage_validation.zip GBM39HSR_dosage_validation.zip \
  --confirm-matching-source \
  --out /path/to/new/family_dosage/reports
```

This replays the prior review byte-for-byte, checks every family footprint
against an independent interval-containment implementation, checks every
requested exact interval sum against an independent signed graph search,
and checks all relative-ceiling arithmetic. It creates a self-digested
`family_dosage_plan.json` for the live step. The plan includes exact family
identities, original source archive digest, strict graph digests and prior
review digests.

## Live validation (optional, real BAM required)

Use the plan emitted by the saved validator unchanged, the original
ambiguity archive, the matching sample's original relative dosage archive,
and the coordinate-sorted and indexed original BAM. Run separately per sample:

```bash
python -m validation.validate_family_dosage live \
  --plan family_dosage_plan.json \
  --bundle ambiguity_graph_validation.zip \
  --dosage-bundle COLO320DM_dosage_validation.zip \
  --sample COLO320DM --bam COLO320DM_hg19.bam \
  --confirm-bam --out /path/to/new/live_family_dosage/reports
```

The live command checks the plan digest and source archive and strict graph
digests, validates family identities, and requires every requested family
interval to lie in the declared regions. It relies on the earlier saved
validator for provenance of the family inventory, rather than rerunning all
ambiguity scenarios in the live job. It replays the exact original strict
regional graph against the live BAM, then scans the autosomes once with the
existing discovery-depth primitive and compares **every** window and median
with the archived dosage discovery. BAM and BAI stamps must remain unchanged.
The new target intervals and previous measured segments are partitioned at
all their endpoints into disjoint atoms; count each atom with the matched
filter, independently recompute primary CIGAR matched bases, and check that
the atom sums reproduce all original measured segment counts exactly. No
full-BAM checksum or reference FASTA sequence verification is claimed.

This fills exact interval sums without estimating subsegment depth.
The minimum length / normalization exclusions remain. Failed provenance,
counts or replay checks stop rather than writing partial live results. The
live workflow has an invented-BAM regression fixture; actual sample live
validation still requires running it on the original real BAMs.

## Output

- `manifest.json`: scope, input identity status, baseline, family assessment
  counts, depth-only profile counts, independent checks.
- `families.tsv`: original family ID, review tier/order, exact profile ID,
  relative ceiling, applicability and assessed fraction.
- `profiles.tsv`: full multiplicity profile, circle/open member counts,
  relative ceiling, limiting intervals and unassessed reasons.
- `profile_intervals.tsv`: exact inferred/measured counts and arithmetic per
  profile interval.
- `family_dosage_plan.json` (saved mode): verified replay-derived family plan.
- `live_atom_depth.tsv` (live mode): all independently compared atom counts.

These tables intentionally remain separate from application GUI and prior
candidate rankings. No joint depth fit across mutually exclusive breakpoint
scenarios is performed.
