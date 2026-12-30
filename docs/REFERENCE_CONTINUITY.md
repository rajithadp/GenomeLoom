# Experimental bounded reference continuity

**Development only.** This fixed policy was selected after evaluation of the
GL-EXT-035 Decoil-derived amplified-linear control. It has not been validated
on independent data. The ordinary reconstruction and existing linked/gap
completion pipelines are unchanged by default.

## Motivation

The frozen GL-EXT-035 coherent scenario had 12 atoms, six variant junctions,
zero reference junctions, two circular and zero open hypotheses. All eight
internal graph cuts nevertheless had eligible spanning reads. The uninterrupted
20 bp matched-block rule admitted none. A diagnostic graph-only preview added
all eight reference junctions and enumerated six circular and 86 open hypotheses.
One open hypothesis reproduced all five ordered internal junctions at exact
coordinates; neither molecular terminal was recovered (94,825 and 98,800 bp
excess). This is development evidence, not proof of correct full reconstruction
or physical topology. The subsequent bounded CIGAR prototype reproduced the
same candidate counts while recalculating ordered constraints.

## Fixed policy

Original 20 bp uninterrupted anchors stay admissible. Otherwise one eligible
unblocked actual detailed record must contain at least 20 reference-aligned
columns on each flank within 50 bp of the cut. Allow at most 10 bp per local
indel and at most 20 bp total local indels. Count complete lengths of deletions
intersecting the local window and insertions placed inside the window; reject a
deletion strictly straddling the cut. `M`, `=` and `X` are aligned columns, not
identity-certified bases. Nearby indels can be true variants; admission is
not a claim of exact sequence identity or physical molecule continuity.

Distinct-key aggregation, blocked keys, structural filters and minimum
reference support remain unchanged. Exact and bounded-only reference read-key
counts are recorded without double-counting; if a key has both types it counts
as exact. The same predicate is used for individual middle-record bridges and
reference junctions. Variant projection, original variant support, segments,
coverage and search bounds are unchanged. Only the coherent 20 bp scenario is
supported; recovered-link conditionals, production integration, automatic
discovery changes, terminal trimming and gap completion are not part of this
experiment. Reports are labelled experimental and must not be presented as
native frozen results. Search incompleteness does not establish absence.

## Replay a frozen coherent scenario

```bash
python -m pytest -q tests/test_reference_continuity.py
python -m validation.validate_reference_continuity \
   --bam /path/to/aligned.bam \
   --coherent /path/to/scenario_coherent_20.json \
   --out /path/to/new_bounded_reference_rebuild.json \
   --confirm
```

This wrapper independently replays the original reference evidence, verifies
the original coherent graph/evidence and search report, then rebuilds from the
same records. It verifies variant/depth invariance and recomputes distinct-key
reference-support accounting independently of the graph builder (using the same
policy). It refuses to overwrite an existing output or to run without explicit
confirmation. It does not consult simulation truth. The input coherent file SHA,
policy, original graph hash, original candidate counts, rebuilt evidence and
search result are saved in a separate JSON.

## Independent validation before integration

GL-EXT-035 and any already evaluated samples are development/replay cases only.
Pre-register the policy and search budget before using new held-out reads.
Include background-only negatives, amplified linear controls with tandem
repeats and inversions, circles with repeats, varied indel rates and depth,
and realistic ambiguous small variants. Evaluate reference support precision
and recall where independently defined, internal ordered junction accuracy,
full circular/linear architecture accuracy with separate terminal tolerance,
false circular candidates on amplified linear controls, hypothesis burden,
and search truncation. Preserve all failures; do not infer physical ecDNA from
a graph cycle. Do not select thresholds after accessing held-out truth. Keep
terminal inference and dosage-aware prioritisation separate from this policy.
