# Ordered evidence recovery audit

GenomeLoom's chain-aware depth allocation currently uses the ordered constraints recovered from its regional BAM graph. The exact COLO320DM and GBM39HSR validation reports have only single-variant constraints. Before changing the evidence model, this diagnostic measures where longer chains are lost.

The audit is **opt-in and research-facing**. It does not change the default reconstruction, accepted junctions, read support, breakpoint clustering, graph search, dosage model, or user-facing workflows.

## Run

From the repository root in the GenomeLoom environment:

```bash
python -m validation.validate_evidence_recovery \
    --bam /path/to/original.bam \
    --bundle /path/to/dosage_or_breakpoint_validation.zip \
    --out /path/to/new_audit_directory \
    --tolerances 0 2 5 10 20 \
    --confirm-bam
```

Use the original indexed BAM (including its compatible index) and a saved dosage or breakpoint validation archive containing the exact regional reconstruction. The caller must confirm specimen and reference pairing. Input regions, evidence settings and search limits are taken from the saved exact report; only the declared breakpoint tolerance varies. The BAM header fingerprint is checked, and exact evidence and candidate outputs must replay. Mount-specific file stamps can differ from the original report; the current BAM/index must remain unchanged during the run. The audit fetches the selected regions once, not the whole genome. Each scenario is built with and without the observer and must produce identical evidence. Clustered scenarios must retain the exact original variant support inventory. When the archive contains a corresponding saved clustered report, that report must also replay.

## Interpret the results

`summary.tsv` contains the nested read-key funnel for every tolerance:

1. At least three eligible alignment geometries.
2. Actual records form an accepted ordered read group under the existing strict rules.
3. At least two local variant-transition observations.
4. At least two observations map to accepted variant junctions.
5. At least two accepted observations are consecutive.
6. At least one retained chain contains two or more accepted variant transitions.

The separately recorded count of raw read keys with three or more fetched alignment representations is not necessarily a superset or direct denominator for this funnel: raw representation fingerprints and parsed geometry identities have different deduplication semantics. All counts refer to read keys, not independent molecules.

Each `audit_*bp.json` includes the first group failure, rejection counts, missing SA geometry hints inside/outside declared regions, query-order/gap failures, accepted and below-threshold variant observations, reference-bridge attempts and resulting chain support. Failure categories can overlap; first-failure counts reflect the existing filter order. SA hints are not recovered alignments or new structural evidence. A failed bridge indicates that the current exact graph cannot retain that chain under its existing rules. It does not establish that the biological connection is absent. Multiple accepted transitions can include repeated junction IDs.

`manifest.json` records the source fingerprints, sample, scenarios and stated scope. The audit exports aggregate diagnostics, not raw read names, CIGARs or sequences.

Use the outputs to decide which evidence-recovery improvement deserves a separately tested implementation. Do not select thresholds merely because they increase the circular candidate count. Candidate enumeration, read compatibility, dosage fitting and physical ecDNA/HSR classification remain distinct questions.
