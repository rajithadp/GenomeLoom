# Experimental discovery and ambiguity-aware review v1

This **opt-in synthetic development workflow** integrates the parameter choices
and shortlist rule explored on GL-EVAL-v2. It is not a new independent accuracy
measurement. The production automatic discovery workflow and UI defaults remain
unchanged. No ground truth is supplied to reconstruction or review.

## Fixed policy

- 100 kb primary matched-alignment depth windows; minimum depth remains 3.
- Experimental seed threshold `max(3, 3 * median_primary_depth)` and minimum
  contiguous seed span 100 kb (original: fivefold and 200 kb). Original filtering,
  padding, ranking order and region budgets remain unchanged. This is an
  alternative **coarse** discovery policy, not the existing 10 kb adaptive
  discovery workflow. It may admit artifacts or omit low-depth/short seeds.
- Existing exact evidence thresholds, coherent-port tolerance 20 bp, reference-run
  limits (8 runs, 3 atom occurrences, 300 candidates, 100000 expansions).
- Existing conditional overlap scenarios, 0 bp terminal indel budget primary;
  2 bp remains a saved sensitivity comparator, not part of the primary review.
- Within each independently replayed graph, use the existing 10 kb minimum
  observation length, local single-profile nonnegative depth fit and all rank-1
  ties. Retain unassessed candidates explicitly. Recursively add components of
  observed exact integer alias witnesses only when their reported chain
  compatibility union agrees. Closure is **directed** (target to components),
  never propagated between graph scenarios.
- Keep all circular hypotheses and emitted open paths; shortlist is a review
  inventory, not a simultaneous mixture or a classifier. Open paths are not
  prioritised by this module. Work-limited aliases/searches remain visible.

The core functions `replan_discovery(saved, confirmed=True)` and
`review_circular_candidates(evidence, report, confirmed=True)` are in
`genomeloom.experimental_protocol`. They do not mutate inputs or default
constants. The saved depth replay checks the original plan before applying the
experimental parameters. Live reconstruction checks source BAM/BAI stamps and
header identity. Saved-report replay verifies source metadata, graph identity and
candidate search replays, and audits profile fits and exact alias witnesses.
Stamps/header hashes are not whole-BAM checksums.

## Replay already completed GL-EVAL-v2 development experiment

Use the dependency-complete feature branch, not the frozen worktree. No BAM
access or realignment is required by these commands. Existing folders are
read-only inputs; choose a fresh review directory.

```bash
BASE="$HOME/genomeloom_validation/frozen_eval_v2"
python -m validation.validate_experimental_protocol replay \
    --baseline "$BASE/results/baseline" \
    --results "$BASE/discovery_overlap_experiment_v1" \
    --out "$BASE/integrated_protocol_review_v1"
python -m validation.validate_experimental_protocol evaluate \
    --truth "$BASE/dataset/truth" \
    --review "$BASE/integrated_protocol_review_v1" \
    --out "$BASE/integrated_protocol_evaluation_v1.json"
```

Expected *development* values to verify against the earlier manual experiment at
10 bp tolerance: junctions 62/69, full circular inventory 178 hypotheses/17 of
21 truth structures, original review 75/15, ambiguity-aware review 123/17;
open inventory 1658/0 of 3 exact structures. These are comparison targets, not
hardcoded within the software. Search/plan incompleteness and failures are not
interpreted as biological absence.

## Reconstruct on a new synthetic input panel

Provide a complete standard baseline from `validation.run_independent_simulation`
(or the frozen runner's baseline layout), including indexed `aligned.bam`,
original discovery and input manifests. The new runner reuses the alignment and
replans from saved depths. It never mutates the baseline or accesses truth. Run
batches to completion (use distinct output directories for different panels):

```bash
python -m validation.validate_experimental_protocol run \
    --inputs "$DATASET/inputs" --baseline "$STANDARD_RESULTS" \
    --out "$EXPERIMENTAL_RESULTS" --next 4
python -m validation.validate_experimental_protocol replay \
    --baseline "$STANDARD_RESULTS" --results "$EXPERIMENTAL_RESULTS" \
    --out "$REVIEW"
python -m validation.validate_experimental_protocol evaluate \
    --truth "$DATASET/truth" --review "$REVIEW" --out "$EVALUATION_JSON"
```

Repeat `run` to resume terminally recorded results. The run manifest records
input manifest and baseline manifest digests, code digests, Python/pysam/samtools
versions and policy. Interrupted partial sample directories are not overwritten;
preserve them separately before rerunning. Errors/failed conditional runs can
retain a coherent baseline if it exists, but are explicitly incomplete/unusable.
The workflow creates symlinks to original BAMs, not additional BAM copies.

Evaluate only after all samples have terminal statuses. Independent evaluation
of this post-hoc policy requires a new panel generated and scored with a frozen
protocol and no tuning on those outcomes. Real data and equivalent-input external
caller comparisons remain separate research tasks. Read depth and chain unions
are not molecule abundance, physical ecDNA localisation or reliable biological
classification; no witness of an alias does not prove identifiability.
