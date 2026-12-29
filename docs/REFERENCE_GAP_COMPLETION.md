# Experimental evidence-supported reference gap completion

## Rationale and limitations

The frozen fresh V4 evaluation of commit `1663555` recovered 22/28 circular
truth structures and 101/108 truth junctions at 10 bp. GL-V4-031 recovered all
five junctions across its independent scenario inventory, but one required
reference fragment was missing an internal 50,415 bp interval between adjacent
linked discovery windows. A later BAM audit and region gap-completion preview
recovered its correct five-fragment circle (maximum endpoint difference 4 bp).
This was **post-hoc development using revealed ground truth**.

Across the 32 V4 samples, the preview admitted one gap-bearing sample, rejected
the gaps of ten samples, and found no bounded gap candidates in 21 samples.
Adding the independently rebuilt coherent graph's exact predictions to the
unchanged original full inventory increased circle recovery from 22/28 to 23/28
(228 to 229 circular hypotheses), unchanged junction recall (101/108), and
zero circular predictions across eight circular-negative controls. Four of
these controls were unsearched in the original protocol. Open hypotheses
increased from 2797 to 2816 with 0/4 open truth structures recovered. No
biological localisation, clinical validation, specificity guarantee, or new
independent benchmark is established. The thresholds were selected after
examining GL-V4-031.

## Opt-in API

The original automatic discovery, linked reconstruction, search settings and
Streamlit workflows are unchanged. The new, explicitly separate API requires
an indexed coordinate-sorted ONT BAM and the verified original reference FASTA
with adjacent FAI, as in the linked protocol:

```python
from genomeloom.reference_gap_completion import reconstruct_gap_augmented_bam

result = reconstruct_gap_augmented_bam(
    bam,
    sample="sample",
    assembly="GRCh38",
    reference=reference,
    reference_sha256=reference_sha256,
    confirmed=True,
)
```

This runs the existing **local** linked reconstruction unchanged. It screens
only positive same-chromosome gaps between consecutive, non-overlapping linked
regions. No truth, user-supplied target coordinates, new depth seeds or implicit
graph edges are used. A zero or nonpositive genome median cannot admit a gap.

* Individual gaps at most 100 kb; combined added span at most 200 kb, in
  addition to existing graph-region/fetch limits. If budget limits preclude
  the combined addition, withhold it explicitly rather than selecting a subset.
* Examine consecutive 5 kb tiles (including the possibly shorter final tile).
  Require at least 1.5 times the genome median primary depth in every tile and
  at least 3 times that median for the length-weighted gap mean. The local depth
  is conservative actual-record eligible primary matched bases per distinct
  local read key; it is not calibrated copy number or exactly the original
  genome-wide primary depth filter.
* At every tile boundary **and both ends** of the gap require at least two
  distinct eligible read keys with a single actual uninterrupted CIGAR
  match block spanning 20 bp on each side. Supplementary records can supply
  crossing support. Duplicate record blocks do not inflate read-key counts;
  conflicting distinct local primary representations are excluded. This does
  not prove uninterrupted all-position or molecule-wide continuity.
* Retain original regions and rebuild the coherent 20 bp graph independently
  using actual regional BAM evidence and the existing reference checks and
  search limits. Recheck the original coherent graph hash, raw candidate counts
  and search status first. No additional overlap scenario generation or
  candidate ranking takes place on the enlarged plan.

`original_linked` contains the original report unchanged, including the original
review and ambiguity-aware inventories. `gap_completion` records the gap audits,
proposed regions, coherent replay and new graph's compact exact inventories
(where applicable). `augmented_full` is an unranked exact union of original
full and the separately generated coherent hypotheses, never a joined graph.
It intentionally preserves prior candidates, so an increased recall in this
union cannot by itself demonstrate ranking improvements or lack of false
positives. Incomplete searches, withheld budgets and preview failures are
explicit; changed BAM/index/FASTA provenance fails closed. Never interpret
unsearched/incomplete results as confirmed absence.

## Integration replay of the V4 development preview

The original frozen V4 worktree and previous output remain intact.
Use a *new* detached worktree at the previous V4 commit, apply only the
integration patch there, and run tests:

```bash
conda activate genomeloom
cd ~/GenomeLoom

CODE="$HOME/genomeloom_validation/gap_completion_code_1663555"
BASE="$HOME/genomeloom_validation/fresh_linked_eval_v4"

git worktree add --detach "$CODE" 1663555
cd "$CODE"

PATCH="/mnt/c/Users/rajit/Downloads/GenomeLoom_reference_gap_completion.patch"
git apply --check "$PATCH" && git apply "$PATCH"

python -m pytest -q tests/test_reference_gap_completion.py
```

Do not copy the V4 harness into this new worktree or edit the original one.
The validator verifies the original code hashes (except the four separate
V4 harness files, if absent), commit, software versions, reference/FAI,
review and saved original/preview record digests. Replay in batches:

```bash
python -m validation.validate_reference_gap_completion \
    --base "$BASE" \
    --preview "$BASE/gap_completion_preview_v1" \
    --out "$BASE/integrated_gap_completion_replay_v1" \
    --next 4
```

Samples without bounded candidate gaps verify the saved gap inventory without
new alignments. The other samples are realigned individually, and the original
linked region plan and all three method inventories are replayed by the live
core. The validator compares the complete saved gap audit, proposal, status
and coherent graph inventory, and checks exact augmented hypothesis agreement.
No truth is opened. BAMs are staged in per-sample temporary directories, which
are reclaimed during normal completion. A failed replay stops rather than
replacing the expected record. Output is a new manifest, one replay result per
sample and a total summary at 32/32. This verifies implementation concordance,
not independent accuracy. Later freeze and validate the policy on a fresh panel
and external data before any default change.
