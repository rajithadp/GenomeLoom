# Experimental structural read-linked region expansion

This is an opt-in region-planning layer for GenomeLoom, **not an ecDNA
caller, new accepted breakpoint evidence, or a graph reconstruction mode by
itself**. It preserves the original automatic/adaptive/UI defaults.

## Motivation and development evidence

On the frozen v3 32-sample synthetic evaluation, the experimental v1
depth/overlap/ambiguity workflow recovered 15/28 circular architectures
and 68/92 junctions at 10 bp. Post-hoc actual-record diagnosis found
locally eligible anchored evidence for all 22 missing circular junction
observations in the low-depth regime. The subsequent two-round planning
experiment contained all 84 true circular junction pairs within its local
expanded regions, including every low-depth circular breakpoint. Full
low-depth fragment-span containment remained 10/14. Reconstructing the
expanded plans with the unchanged graph/conditional recovery/search/review
protocol gave the following development results:

| Region plan | Circles | Junctions | Low-depth circles | High-depth circles | Negative samples with circles |
|---|---:|---:|---:|---:|---:|
| Original experimental v1 | 15/28 | 68/92 | 2/14 | 13/14 | 0/8 |
| Strict linked | 20/28 | 83/92 | 7/14 | 13/14 | 0/8 |
| Local linked | 21/28 | 87/92 | 8/14 | 13/14 | 0/8 |

These are **post-hoc development** results on the same panel, not fresh
validation of the integrated code, clinical performance or superiority over
other callers. Open/linear architecture recovery was 0/4. The v3 panel uses
paired geometries and a simplified synthetic read model. An observed
hypothesis union is not a uniquely identified physical molecule.

## Fixed planning policy

1. Replay the original 100 kb automatic depth inventory, or the opted-in
   existing experimental v1 3x/100 kb seed policy. Require the exact indexed
   BAM file stamps, header identity and reference dictionary. Keep initial
   regions, depth settings, seed decisions and source separate and unchanged.
2. Fetch actual record metadata only in the current regions. For eligible
   nonsecondary anchors, look up actual nonsecondary SA-reported partner
   starts with the BAM index. Match read group/name and exact alignment
   geometry; SA tags alone never supply a split pair. Retain actual-record
   metadata, not read sequences or names, in reports.
3. Require a unique primary and geometry representation, consistent original
   query length, and no unresolved SA-reported geometry in the group. The
   strict method requires the existing whole-read nonoverlapping chain
   eligibility. The local method may propose regions from two adjacent
   locally eligible reciprocal actual records with query overlap up to 10 bp
   and the existing maximum gap of 100 bp. Local pair evidence is not an
   accepted breakpoint, does not imply a complete valid chain, and does not
   establish microhomology. Mapping quality, length and internal-indel
   limits use unchanged EvidenceSettings defaults.
4. Only pairs with at least one actual alignment overlapping the current
   regions and an endpoint outside the effective regions may propose
   expansion. Group observed oriented pairs with bounded 20 bp endpoint spans
   (no transitive chaining); support uses the union of distinct read keys,
   never summed raw pair counts. Rank by support, strict support then
   coordinates. At least two distinct keys are needed. Pad outside
   endpoints by the existing 100 kb discovery padding, clip to header
   lengths, merge touching/overlapping intervals, and retain every
   original region. Region count and span remain bounded at 8 and 5 Mb.
   Explicitly report below-support, already-contained and budget-omitted
   proposals. No unsupported intervening reference interval is filled
   just to connect a pair of windows.
5. At most two independent indexed planning rounds, stop early if the plan
   does not change. Existing per-round raw fetch (100,000), partner-start
   lookup (2,000), lookup record-occurrence (200,000), SA-hint (100,000) and
   per-read representation limits apply. Exceeding work bounds raises an
   error, with no partial result emitted by the CLI. This is not a whole-BAM
   or genome-wide read completion procedure. No initial depth seeds means
   no read-linked expansion.

The planner may propose intervals on a BAM-header contig not selected by the
autosomal depth screen. It is not a biological classification of that contig.
Mapping artifacts, noise, nearby distinct breakpoints and under-sampled
regions remain limitations. The strict and local variants are separate
plans; do not combine their outputs into a new unsupported graph.

## Python API and CLI

```python
from genomeloom.linked_region_expansion import discover_linked_bam
# Explicitly opt into a live indexed ONT BAM and declared assembly.
result = discover_linked_bam(
    "/path/sample.bam", sample="sample", assembly="GRCh38",
    depth_policy="experimental_v1", variant="local", confirmed=True,
)
# result["depth_discovery"] remains the unexpanded replayable snapshot.
# result["expansion"]["result"]["regions"] is the proposed search region list.
# result["effective_discovery"] retains the original depth plan separately.
```

Generate a proposal from a JSON depth snapshot:

```bash
python -m validation.validate_linked_region_expansion plan \
    --bam /path/sample.bam --discovery /path/discovery.json \
    --variant local --out linked_plan.json --confirm-bam
```

Or perform live depth discovery and planning:

```bash
python -m validation.validate_linked_region_expansion discover \
    --bam /path/sample.bam --sample sample --assembly GRCh38 \
    --depth-policy experimental_v1 --variant local \
    --out linked_plan.json --confirm-bam
```

Both commands are read-only with respect to the BAM and existing reports,
require a new output filename, and do not produce candidates. The effective
discovery snapshot is marked as a *linked* plan, not an ordinary depth
discovery report. Do not pass it off as an unchanged automatic depth
discovery or dosage baseline. The planner now also has a separate experimental [end-to-end reconstruction
workflow](LINKED_RECONSTRUCTION.md). Default UI integration and fresh
independent end-to-end evaluation remain separate steps.

## Exact saved-preview replay

In the feature branch with this patch applied, keep the old detached v3
worktree, data and results unchanged. Run:

```bash
BASE="$HOME/genomeloom_validation/fresh_protocol_eval_v3"
python -m validation.validate_linked_region_expansion replay-v3 \
    --base "$BASE" --plan "$BASE/linked_region_plan_v1.json" \
    --out "$BASE/integrated_linked_region_replay_v1.json" --confirm-bam
```

The validator verifies every saved source discovery, BAM/index snapshot and
input manifest, replays both complete plans for every sample, and compares
all original/expanded regions, lookup counts, bounded cluster members,
distinct-key counts, proposal decisions and statuses. The original standalone
preview and targeted validation code remain unchanged; the core module
does not import the validation package. Require 64 passing branch replays
before reporting implementation concordance. This replay never opens truth,
does not reconstruct, and is not an independent accuracy benchmark.

The focused unit tests use invented indexed BAM records (strict chain,
10 bp overlap, unobserved SA partner, poor MAPQ, singleton support and
second-round propagation), verify integrity checks and exact key unions,
test region/lookup bounds and explicit no-discovery handling, compare raw
lookup metadata with the existing targeted validator, and exercise both
CLI planning paths. Full-panel replay must be done with the original BAMs.
