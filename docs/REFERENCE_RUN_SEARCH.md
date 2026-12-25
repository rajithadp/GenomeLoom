# Experimental reference-run reconstruction

## Why another search mode?

The native reconstruction limits the number of segmented fragment occurrences.
Adding a breakpoint can split one previously traversable interval into several
atoms. A path may therefore fail the native fragment limit even if its exact
coordinates and every required junction remain in the refined graph. The native
method, its report schema and its defaults are not changed.

The separate `genomeloom.reference_run_search` module searches the **same
declared graph** with a different structural complexity bound. For a closed
variant-containing traversal, the number of uninterrupted reference runs equals
the number of variant junction occurrences (including the closing junction).
For an open traversal it is one plus the number of variant junction occurrences.
Every traversed reference junction must actually exist in the source graph.
A variant-labelled edge always ends a run, even if it is collinear.

There is no physical contraction of the graph. Every atom, orientation,
junction, occurrence, base-pair traversal offset, multiplicity, chain constraint,
and optional capacity remains available. The atom multiplicity bound remains
in force; a pure subdivision that preserves all edges and exposure does not
increase the multiplicity needed at any reference base. Adding evidence or
changing reference connectivity is not pure subdivision and can still change
the set of feasible walks.

## Search and limits

- Circular walks begin immediately after a declared variant edge. Every
  variant-containing cycle has such a rotation. Restrict variant-entry states
  to be no smaller than the starting oriented state, but reference entries may
  be smaller. Emit closure only through a variant edge into the initial state.
  Rotation, reverse-complement and exact periodic-lap redundancy are removed
  on the original raw tokens. Repeated nonperiodic occurrences are retained.
- Open walks start and finish at exposed ports and contain at least one variant
  edge. Open paths are never rotated or circularised.
- Search exact run-count layers in increasing order. The default experimental
  bound is four runs. The validation explores four, six and eight separately;
  four is an exploratory low-complexity starting point, not a biologically
  calibrated threshold.
- Each topology has **one shared raw edge expansion budget** and candidate
  budget across the layers. Reference steps and repeated work cost expansions.
  The search is iterative, not recursion-depth dependent. Atom count may exceed
  the native 12-fragment limit, but never graph segment count times per-atom
  repeat limit. Layered searching is intended to retain completed low-complexity
  inventories if higher layers truncate; it can do more raw work than the
  native search, and does not guarantee computational speedup.
- `completed_reference_run_bound` means every eligible path in layers through
  that bound was enumerated. The first unfinished layer may contain only a
  subset; higher layers are not searched. A non-emitted feasible path in an
  incomplete layer is not evidence that the molecule does not exist.
- The distinct report includes exact chain comparisons under the existing
  work bound, optional original per-edge/atom dosage capacities (not fitted
  copy number), and exposed ports if regions supplied. Full-lap embedding
  comparison is **not assessed** in this separate experimental report.
  Do not load its JSON as the native reconstruction schema or as a physical
  ecDNA/HSR classification. No GUI or default workflow change is made.

## Saved-graph validation (no BAM scan)

Run from the checkout:

```bash
python -m validation.validate_reference_run_search \
  --bundle /path/to/ambiguity_graph_validation_9x1yn89e.zip \
  --run-bounds 4 6 8 \
  --out /path/to/new/reference_run_validation
```

This validator expects the two-sample ambiguity-graph validation archive. It
replays every native circular/open report and verifies the unchanged graph
hash, original strict variant support, original regions, and declarations.
The new mode uses the original repeat, candidate and raw expansion budgets.
It independently enumerates every completed run layer using a raw-port oracle
(with a fixed 500,000-edge oracle work limit). If that independent work limit
is reached, the status is reported as not assessed, not as PASS. Exact graph
lift witnesses are checked for every emitted candidate, and supplied chain
matches are independently checked where assessed. Each old native and strict
baseline path is separately lifted into the new graph using exact interval
tiling and original transition kinds. Open ends must remain exposed. A feasible
path in a completed layer must be present in the new output; feasibility and
actual emission are kept separate for partial searches.

Output:

- `manifest.json`: input hash, graph count, run bounds and audit counts.
- `summary.tsv`: per graph/run bound, candidate counts, completed layers,
  truncation, oracle and chain-check status, strict/native paths retained and
  novel normalized architecture counts.
- `witnesses.tsv`: source candidate IDs, exact atom tiling and run counts,
  feasible/emitted fields, exact refined tokens or a structural failure
  reason.
- Full experimental reconstruction JSON for each strict graph and the first
  joint graph per indel budget/run bound. Other graphs have summary and witness
  tables; they can be independently regenerated from the original archive.

No alignment thresholds, graph admission rules, raw reads, coordinates, sample
source, candidate ranking, dosage fit, or biological labels change. Saved-graph
replay verifies algorithm behavior, not physical ecDNA presence or improved
biological sensitivity/specificity.
