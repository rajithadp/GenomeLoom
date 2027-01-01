# Experimental terminal boundary proposals

This optional, standalone proposal sidecar leaves the existing GenomeLoom
search, graph, candidate ranking and candidate geometry unchanged. It extracts
the scoring policy from the sealed RCV2 post-hoc terminal hypothesis builder.
It does not estimate statistical confidence intervals, establish physical
molecule ends, rank candidates, choose a candidate or trim its geometry.

## API and input contract

`genomeloom.terminal_localisation.review_terminal_hypotheses(sample_id,
hypotheses, grids)` returns one JSON-serialisable record per input hypothesis,
in input order, without mutation. No ground truth is an input.

* Hypotheses carry `hypothesis_id`, `chrom`, `side` (L or R),
  `lower_cut0_inclusive`, `upper_cut0_inclusive`, and `candidate_members`.
  Preserve the same memberships even if several hypotheses share one maximum.
* Grids are precomputed mappings from the boundary evidence NPZ arrays:
  scalar `chrom`, `start0`, `end0`; strictly increasing integer
  `cut_positions0` (N); `window_sizes_bp` = [1000, 5000, 20000];
  `log2_right_over_left` (N × 3, floating point);
  `left_ambiguous_reference_bases` and `right_ambiguous_reference_bases`
  (N × 3, integers); and, for each side L/R, integer arrays (N)
  `{side}_alignment_centre_events`, `{side}_query_centre_events`,
  `{side}_query_left_control_events`, `{side}_query_right_control_events`.
* Interbase cuts are zero-based, with both interval edges included.
  Exactly one grid must cover each interval and contain its two actual
  boundary coordinates. The frozen generator uses a 100-bp chromosome-anchored
  grid plus interval edges, complete 1/5/20 kb windows with depth pseudocount
  1, and query-end event counts at ±100 bp versus controls at ±1000 bp.
  The caller is responsible for this upstream construction and provenance;
  the API does not reconstruct or authenticate these arrays.
* Unavailable contrasts are nonfinite; unavailable event counts or ambiguity
  counts are represented by negative sentinel values in the source grid.
  Score calculations use the stored floats without rounding or interpolation.

## Policies

For L use right-over-left log2 contrasts; for R negate those contrasts.
All three values must be finite and strictly positive. The score is their
minimum. All exactly equal maxima are retained, with no arbitrary coordinate
tie-break.

1. `depth_only`: all maximum positive scores within the interval.
2. `depth_peak_corroboration`: only the depth-only maxima with query-end counts
   strictly above both available controls and zero ambiguous reference bases
   in every left and right window.
3. `query_conditioned_depth`: all maximum scores among coordinates satisfying
   the same query gate and positive-depth criteria.

No eligible position means explicit abstention; interval and memberships remain
unchanged. Query corroboration is descriptive, not a significance test.
Depth-only is the leading experimental proposal option, not a new default
reconstruction or a validated biological classifier. Other policies are
available for sensitivity analysis; they are not automatically substituted.

## Regression validation

Synthetic tests: `python -m pytest -q tests/test_terminal_localisation.py`.

Run the separate pinned RCV2 replay:

```bash
PYTHONPATH="$PWD" python -m validation.validate_terminal_localisation \
    --root "$HOME/genomeloom_validation/external_benchmarks/decoil_external_templates" \
    --out "$HOME/terminal_localisation_replay.json"
```

The replay verifies the SHA256 of the evidence archive, descriptive maxima
audit, frozen policy and frozen proposal output. It verifies all consumed archive
members, recomputes all 351 hypothesis records from their stored grids and
compares complete records, sample summaries and overall summaries. It preserves
18,604 candidate-membership occurrences across 27 sample records and does not
read evaluation truth. Choose a new output filename; frozen files are untouched.

This is a post-hoc development regression, not independent validation.
The sidecar starts from precomputed grids and intervals: no BAM-to-grid CLI,
terminal interval builder or integration into default inference is introduced
by this patch. An independently frozen end-to-end pipeline is still needed
before claiming generalisable terminal localisation.
