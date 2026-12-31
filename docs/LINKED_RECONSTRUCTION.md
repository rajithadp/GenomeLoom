# Experimental linked-region reconstruction (v1)

The independently callable **local BAM + original reference FASTA** workflow
connects the opt-in linked region planner to the validated regional
reconstruction and candidate-review algorithms. It is not the default
automatic analysis, Streamlit workflow, or external Decoil adapter.

## Policy and limitations

1. Replayable autosomal 100 kb primary-depth inventory; the experimental
   3x/100 kb seed policy is applied, keeping the original floor, filters,
   padding and region bounds. The user must explicitly select strict or
   local [linked region planning](LINKED_REGION_EXPANSION.md).
2. Up to two actual-record-backed expansion rounds. The existing 8-region,
   5 Mb combined span and all fetch/lookup caps still apply. The expanded
   regions are passed to the existing regional graph builder; **a region
   proposal is never accepted as a graph edge**.
3. Independently build strict exact evidence and a coherent 20 bp projected
   port graph from the same expanded regional alignment records. Reference
   edges require actual matched-block anchor support, not inferred bridges.
   Recheck strict observer invariance, exact distinct-key support, and
   independent reference support.
4. Verify the declared original uncompressed FASTA by SHA-256, adjacent FAI
   and all BAM contig names/lengths. The user declaration is necessary:
   these checks do not prove which reference was originally used by the
   aligner. Compare actual stored BAM SEQ along the original CIGAR; neither
   re-align nor invent missing sequence. Use the fixed primary
   **zero-indel, exact 20 bp terminal-anchor** overlap-recovery policy.
   Withhold multi-overlap read groups from additional graph admission and
   evaluate at most one correlated cut per ambiguity component.
5. Apply coherent port projection and bounded circular/open reference-run
   search to each admissible scenario independently. The same 8 reference
   runs, 3 occurrences per atom, 300 candidates, 100,000 raw expansions per
   search and existing scenario-count caps apply. This primary workflow
   does not run the optional 2 bp indel sensitivity analysis.
6. Retain all emitted circular and exposed-port open hypotheses. Apply local
   profile fitting and same-chain structural-alias review separately inside
   each scenario. Report the exact architecture inventory across scenarios
   (circular rotations/reverse complements collapse); do not merge graph
   edges, construct hybrid paths, rank across different graphs, or claim
   that the union represents simultaneously present molecules.

The original strict graph is retained but excluded from the primary
coherent-plus-conditional union, as in the v3 protocol. Empty discovery
produces an explicit unsearched status. No admissible overlap component
reuses the coherent baseline without writing a duplicate graph. An
incomplete bounded joint design, failed conditional scenario, or truncated
search is reported explicitly; no absence conclusion follows. A failed
preflight, strict/coherent baseline, or changed input aborts publication.
An incomplete alias audit is reported separately. Source stamps and header
hashes are not full BAM content hashes. The local profile fit does not
identify a unique mixture or calibrated abundance.

v3 development results: 21/28 circles and 87/92 junctions at 10 bp for the
local plan, versus 15/28 and 68/92 for the unexpanded experimental workflow.
All eight circular-negative samples had no emitted circles. Open structure
recovery remained 0/4. The v3 panel was already used to develop expansion;
it is **not a fresh independent test** of it. Exact inventory replay is
implementation concordance only. Fresh frozen-panel and independent
real-data assessment are still necessary.

## Run on a local indexed BAM

Activate the GenomeLoom environment and supply the actual FASTA used for
the original alignment, its verified SHA-256, and adjacent index.
Use a new output directory. Nothing is installed, uploaded or realigned.

```bash
python -m validation.validate_linked_reconstruction run \
    --bam /path/sample.bam --sample sample --assembly GRCh38 \
    --reference /path/original.fa --reference-sha256 ORIGINAL_SHA256 \
    --variant local --out linked_results --confirm-bam
```

The Python entry point is
`genomeloom.linked_reconstruction.reconstruct_linked_bam`. Without an
`emit` consumer it returns only metadata and exact aggregate hypothesis
inventories; the CLI streams individual scenario files to disk instead of
retaining all graphs in memory. An optional saved discovery input must be
the original unexpanded experimental v1 depth snapshot from the same BAM.
The consumer must not mutate supplied dictionaries.

The CLI writes `manifest.json`, original and effective discovery JSON,
strict/coherent scenario reports, the zero-indel cut audit, and each
searched conditional report with its own candidate review. The manifest
records the exact file names and SHA-256 checksums, planning decisions,
search statuses, scenario provenance, and full/review/ambiguity-aware
candidate inventories. Candidate reports are not directly interchangeable
with the native single-graph UI report format. No raw read names or sequences
are exported by the workflow. The output is local research-only data;
source paths are recorded. Large regional scans and many scenario files
can still be expensive.

## Replay the existing 32-sample v3 development run

After the 64 planning replays have passed, run the new **local** workflow
against the original indexed BAMs and compare its exact circle, open and
junction sets (full, rank-1/review and ambiguity-aware inventories) and
execution status to the saved linked-reconstruction review. Alias-audit
completeness is compared too. Every sample is retained; not-searched
samples remain unsearched. The prior truth is never opened.

```bash
BASE="$HOME/genomeloom_validation/fresh_protocol_eval_v3"

python -m validation.validate_linked_reconstruction replay-v3 \
    --base "$BASE" --variant local \
    --out "$BASE/integrated_linked_reconstruction_replay_v1" \
    --next 1 --confirm-bam
```

Repeat with `--next 4` (or any batch size 1–32) until all 32 comparisons
pass. The validator automatically identifies a single matching
`*review*.json` in the base folder by the linked plan checksum. If it is
elsewhere or more than one exists, supply the existing file using
`--prior-review /path/to/linked_reconstruction_review.json`. The current
run's code/manifest identity and compact per-sample inventory digests
are retained for safe batch continuation. No old result is overwritten,
and duplicate per-scenario reports are not saved during replay. The
original detached v3 worktree and data remain unchanged.

Require all 32 local inventory comparisons to pass before treating the
integrated workflow as equivalent to the prior development experiment.
The strict alternative may be replayed independently with
`--variant strict` and a different output directory.

## Tests

The tests use indexed invented BAM/FASTA fixtures, including an actual
split-supported amplified circular graph produced by the live discovery
path, a recurrent short-overlap split recovered after linked expansion,
independent parity against the earlier validation pipeline, no initial
discovery regions, reference checksum/index failures, a changed source,
bounded conditional planning failure and a 32-sample-shaped replay with
a tampered receipt. They do not measure biological accuracy.
