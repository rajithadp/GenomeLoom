# Combined overlap recovery and coherent port projection (experimental)

The frozen development panel found two missing junctions in otherwise discovered
amplifications. The read-level audit showed overlapping split records; an
independent sequence comparison against the same synthetic FASTA yielded
multiple compatible exact-anchor cut hypotheses. These observations motivate
this experiment, but do not prove which ambiguous nucleotide is the actual cut.

## Limitations and safeguards

- No production setting changes; original exact, ordinary clustered, and
  coherent-only outputs are preserved. The combined path is private and
  experimental. Ordinary clustering and observers cannot be combined with it.
- Reuse the already defined 20 aligned-base terminal anchors, max 10 bp overlap,
  per-anchor budgets 0 and 2 bp insertion+deletion, and original two distinct
  read-key union threshold. Exact-anchor status is determined from original
  BAM SEQ/CIGAR and checksum-verified synthetic FASTA, not truth coordinates.
- Enumerate the existing ambiguity-component scenario plan: one selected cut
  per component, no multi-overlap read admission, no double-counted read keys.
  Bounded one-factor examples are not exhaustive if the joint space is large.
  No choosing a coordinate from truth, including ties.
- After admission, project original strict pairs and selected conditional cut
  pairs together at the already evaluated 20 bp coherent-port tolerance.
  Preserve port side, declared region and correlation of pair endpoints. No
  Cartesian product or manufactured reference continuity. Conditional input
  counts are not all observed exact pairs. Track actual strict/recovered read
  unions in each member and projected pair separately; every recovered read
  contributes exactly one projected transition and no unsupported long chain.
  Projected variants may move or merge; do not claim exact endpoint invariance.
- Recalculate segment depth and reference support using original actual
  records. Verify total matched alignment bases and independent reference
  support. Replay both strict and coherent-20 baselines before any scenarios.
- Use original discovery regions and the same reference-run search bounds.
  Store all scenarios, failed states and truncation explicitly. No physical
  localization, absolute copy-number, dosage fitting or ranking evaluation.
- Evaluate all scenario graphs with the original 10 bp primary and 50 bp
  sensitivity tolerance, after reconstruction. Ranges are conditional
  sensitivities over hypotheses; the maximum is **not** an estimated accuracy,
  selected reconstruction, or evidence of classifier performance.
  No discovery means not searched; it is not a completed search with zero
  candidates. Failed scenarios are not given zero metrics.

This is a post-pilot **development experiment**, not held-out validation,
and does not establish improved accuracy for actual ONT or clinical data.

## Running on the saved simulation v1 panel

Use the original sample inputs and baseline results; do not realign
or overwrite results. The only added index is the FASTA .fai if absent.

```bash
conda activate genomeloom
cd ~/GenomeLoom

WORK="$HOME/genomeloom_validation/independent_sim_v1_A7AV1l"

python -m validation.validate_joint_overlap_ports run \
    --inputs "$WORK/dataset/inputs" \
    --baseline "$WORK/results" \
    --out "$WORK/joint_overlap_ports_v1"

python -m validation.validate_joint_overlap_ports evaluate \
    --truth "$WORK/dataset/truth" \
    --results "$WORK/joint_overlap_ports_v1" \
    --out "$WORK/joint_overlap_evaluation_v1"
```

Per-sample manifests include source/result hashes, sequence provenance,
all scenario plans and statuses, and the original coherent-20 comparator.
Each saved scenario contains the live rebuilt evidence and reference-run search.
Audit files contain pseudonymous sequence-cut observations, not read sequences
or raw read identities. The evaluator writes all scenarios at both tolerances,
matched truth/candidate IDs, and a compact 10 bp summary with scenario ranges.

For an unsearched sample, only the no-discovery state is recorded. If no
ambiguity component admits support at a budget, the coherent baseline is
recorded as the no-admission scenario for that budget.
