# Experimental evidence/depth review v1

**Status:** selected after RCV1 development evaluation; independent validation pending. Opt-in only. Does not change the default reconstruction or UI.

This review replays the frozen coherent, bounded continuity, and conditional terminal reports using the supplemental-inventory contract. It preserves all primary candidates and distinct supplemental candidates, source report ranks and search truncation status. Output references the original report byte digests; it does not rewrite those files or supply new edges, terminals or candidate paths. Circular and open candidates are compared separately; there is no physical topology classification or shared combined search completeness claim.

## Fixed review policy

Within a sample and topology, the proposed review orders by decreasing number of compatible ordered-chain constraints, then increasing relative squared depth residual. Neither the number of chains nor summed chain support is a calibrated probability or independent read count. Equal chain scores and residuals within `1e-12` of the first residual in the tie block share a review group. The first and last positional ranks are reported; candidate IDs only determine display order within a group. No candidate is removed. Exact variant-set and chain-set evidence groups, including strict chain-set supersets within the same variant set, are descriptive annotations, not filters.

Use the same graph segments of length at least 10 kb for every candidate (including unused and zero-depth segments). Divide multiplicities by their integer gcd, and fit observed mean matched-alignment depth by length-weighted nonnegative least squares, normalized by weighted squared observed depths. The primary comparison uses a single nonnegative depth scale and zero intercept; this is a simplifying comparison and does **not** assert biological background is absent. The sensitivity comparison adds a nonnegative intercept. A constant multiplicity profile does not identify independent intercept and scale, and a fit with zero amplification is not positive amplification evidence. Proportional profiles have identical descriptive fits. These models assume one predominant architecture and approximate uniform coverage; neither fits absolute CN, joint mixtures, physical molecule abundance, calibrated background, or statistical confidence. Discovery flanks, mapping bias and multiple architectures may confound fits.

The report also exposes chain-only, existing criteria (chain count, then number of reference runs and fragment occurrences), depth-only zero/background, and chain-first background sensitivity groups. These use the combined emitted inventory for experimental comparison, not a deployed combined ordering. If a necessary depth or chain score is missing for any member, that policy abstains for the whole topology; other comparable policies remain available. No missing score is converted into zero or used to silently demote a candidate. Search truncation remains explicitly visible.

## Replay CLI

```bash
python -m validation.validate_evidence_depth_review \
  --baseline scenario_coherent_20.json \
  --bounded experimental_bounded.json \
  --conditional conditional_terminals.json \
  --out evidence_depth_review.json --confirm
```

The input must be the exact source JSON bytes with the original provenance. The CLI refuses existing output paths. Ground-truth labels and evaluation results are not inputs.

## Development context

On the examined RCV1 panel, all 4,131 emitted candidates (961 circular, 3,170 open) were retained. At 50 bp, the chain-first zero-background review improved worst-case top-1 circular recovery from 3/12 to 6/12, while circular top-10 declined from 10/12 to 9/12. Internal linear top-10 increased from 11/12 to 12/12. These are geometry matches and worst orders among tied candidates, not topology-call accuracy. Full linear recovery remained 0/12. Chain-first background and zero-background policies gave identical aggregate ranking metrics; the simpler policy is the primary experimental comparison. No tuning on an unseen panel is implied. Freeze the source and scoring criteria before using a new holdout.
