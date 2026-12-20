# Experimental breakpoint clustering

The automatic and manual regional analysis settings now expose a breakpoint
clustering tolerance, in base pairs. **0 (the default) retains the original
exact-coordinate method and report schema.** Positive values are experimental.
They can merge genuinely distinct nearby rearrangements.

The original extractor still requires two actual detailed records, reciprocal
SA geometry, the same primary/read identity, query order and other existing
filters. Before applying the variant-support threshold, it groups exact
observations with the same chromosome, endpoint side and declared region.
Highest exact distinct-read support determines an observed representative,
with deterministic coordinate tie-breaking. Each cluster has a maximum
coordinate span of at most the selected tolerance at **both** endpoints.
Transitive chaining beyond that span is disallowed. If several groups fit,
the closest representative is chosen deterministically. This is a geometric
hypothesis rather than independent realignment or breakpoint consensus.

Graph cuts and variant junctions are constructed from observed representatives.
A cluster's support is the union of actual read keys across member pairs.
The report retains every member pair, its exact support and query-gap range,
the aggregate read-pair observations, union support, endpoint spans and graph
acceptance/ID. Support counts may not be summed across different clusters to
infer distinct molecule totals. The reference adjacency test is unchanged.
Read transitions project onto the representative endpoints; multi-transition
bridges still require exact actual-record tiling and can be split when
representative coordinates differ. No sequence realignment, inferred copy
number, calibrated likelihood or ecDNA/HSR physical localization is provided.

## Comparison on a previously analyzed BAM

Use a saved exact-mode reconstruction report and the original BAM with index.
There is no need to redo whole-genome discovery or alignment. The validator
scans the same selected regions once, verifies header identity and full exact
regional evidence/candidate reproduction, then uses the same detailed
records for the listed positive tolerances. It retains separate JSON reports
and a compact TSV summary. The tested tolerance is a maximum span, not a
radius about the strongest observed pair.

```bash
python -m validation.validate_breakpoint_clustering \
    --bam /path/to/sample.bam \
    --baseline /path/to/reconstruction_report.json \
    --out /path/to/new_sensitivity_output \
    --tolerances 2 5 10 20
```

These settings are an exploratory sensitivity series. Do not select a
tolerance on the basis of which one produces an expected ecDNA-positive or
HSR result. Assess preservation of evidence and effects on graph fragmentation,
candidate geometry, ambiguity and search completeness. Benchmark against
independent reference samples before selecting a default. The baseline
report remains untouched.
