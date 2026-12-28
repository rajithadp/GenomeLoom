# Experimental coherent breakpoint-port connectivity

The ordinary production exact and pair-clustered graph paths are unchanged.
The experimental validator starts from an exact saved report and never uses
published architectures, truth coordinates, external caller junctions or dosage
to select a port. Use the same predeclared regions and evidence thresholds.

Pair clustering can give different representative coordinates to a shared
breakend when adjoining variant links have different partners. Several very
close cuts can then require reference connections that are absent under the
original contiguous matched-block anchor rule. This is especially important
for repeats: a duplication junction can be observed yet disconnected from
the segment needed to traverse it. This is a hypothesis, not a proof of
why any particular biological reconstruction fails.

## Plan and live scenario

- Group *oriented* ports across distinct original exact pairs within one
  declared region and one chromosome/side. Region-edge ports remain exact.
- Highest individual exact-pair read count anchors a group, with deterministic
  coordinate tie-breaks and nearest-first admission. The entire group span is
  bounded; no transitive chains. Read counts are not added to rank ports.
- Preserve the original pairing and directed transitions. Both projected
  endpoint coordinates occur in the data individually, but their combination
  need not occur as an exact pair. Explicitly label this fact. Freeze implicated
  groups if projection would collapse distinct endpoints into a single port or
  turn a variant into a reference-equivalent pair.
- The saved-count preview reports lower/upper union bounds (maximum member
  count and sum of member counts). It cannot assert actual union support or
  reference connectivity and does not construct any graph.
- Live scenarios use the union of **actual distinct read keys** for every
  projected pair. Rebuild segment partition, recalculate reference support
  with the unchanged detailed CIGAR matched-block anchor criterion and
  preserve conservative actual-middle-record chain requirements. A projected
  variant does not itself supply reference continuity.
- Independent validator replays the original strict report, checks original
  pair count conservation and live union bounds, checks all reference edges
  directly from actual records, compares total matched-alignment bases across
  partitions, then enumerates bounded native and reference-run circular and
  open hypotheses. Truncation does not establish absence.

Nearby real distinct events may still merge or lose precise geometry in this
experiment. Different settings may create different hypotheses, including
incorrect repeat multiplicities. No abundance fitting, reference sequence
realignment, physical localisation or clinical/biological classification.
Do not promote a setting from a single benchmark to a default.

## Invocation

Saved-only count preview (no BAM or genome scan required):
```bash
python -m validation.validate_coherent_ports \
    --bundle sim_1502_partial_benchmark.zip \
    --out /path/to/new/preview
```

Live actual-record replay on the same indexed BAM:
```bash
python -m validation.validate_coherent_ports \
    --bam /path/to/sim_1502/mapping/ngmlr.bam \
    --bundle sim_1502_partial_benchmark.zip \
    --tolerances 2 5 10 20 --run-bound 8 \
    --confirm-bam --out /path/to/new/conditional_reports
```

ZIP archives may use any file extension; uncompressed exact JSON is accepted.
For ambiguous ZIP members, specify `--member native_0bp.json` or the appropriate
exact report. Output directories must be new. No BAM copy or new alignment is
written. Files prefixed with `conditional_` are experimental, not production
results. `preview_*` can be generated without any live data. The live validator
does not score against truth; use the same fixed external evaluation tolerance
on the generated reports after validation.

## First benchmark preview

The saved sim_1502 strict report has 436 observed exact pair identities
(including below-threshold pairs). The 2/5/10/20 bp shared-port plans have
188/102/54/30 projected pairs respectively. At 20 bp the projected pair
representing the repeated chr12 region has the same oriented coordinates
as the two partner links' corresponding ports. This is a saved-count
hypothesis only; the true distinct-key unions and reference connectivity still
need live BAM replay. No simulated truth was used to generate the plans.
