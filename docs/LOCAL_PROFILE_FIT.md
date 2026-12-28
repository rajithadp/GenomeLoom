# Experimental local multiplicity profile prioritisation

This is a saved-data conditional review tool, not a reconstruction method
or a physical ecDNA classifier. It does not change the default algorithm,
reference edges, candidate search or the evidence thresholds. It complements
the existing relative/family/joint dosage models when a sample has negligible
background (for example simulated amplicon-only data with a zero autosomal
median), by fitting a **single unknown scale without a normal-genome baseline**.

## Model

Use precisely the same length-filtered graph segments for every candidate in
one scenario. Include zero-depth observations and segments absent from the
candidate (multiplicity zero). Derive mean depth from matched alignment bases
divided by segment length. Default minimum segment lengths 1,000, 10,000 and
50,000 bp are separate sensitivity scenarios, not selected against truth.
No depth cutoff is applied. Require at least two positive-depth eligible
segments; a candidate with no occurrences on eligible segments is unassessed.

With observation depth `d_i`, length `l_i` and candidate multiplicity `m_i`,
fit the single nonnegative depth scale

```
alpha = sum(l_i * m_i * d_i) / sum(l_i * m_i^2)
loss  = sum(l_i * (d_i - alpha*m_i)^2) / sum(l_i * d_i^2)
relative_RMS_residual = sqrt(loss)
```

All segments use the same zero-intercept model. The relative RMS residual is
a normalized descriptive mismatch (0 perfect, 1 zero explained signal under
this loss), not a probability, uncertainty interval, biological accuracy or
calibrated confidence. No genome-wide normalization is required or inferred.
The assumptions of negligible background, approximately uniform sampling and
one predominant architecture are strong. In a real sample, other amplifications,
mixed molecules, ploidy, alignment bias and coverage variation can invalidate
this interpretation. Do not rank physical circular versus linear localisation
with this fit. Compare circular and exposed-port open inventories separately.

Group all proportional integer multiplicity vectors by dividing out their
greatest common divisor. Same primitive ratios receive the same fit, and all
member paths are retained; indistinguishable global repeat scaling is not
absolute copy number. Numerically tied profile losses use absolute tolerance
1e-12. This is only an arithmetic tie convention, not a statistical test.
Closely related profiles are not assigned posterior support. Candidate-level
distinct junction read counts and per-edge multiplicities are reported
separately, without summing these overlapping evidence sets into a score.
Report accepted edges absent from emitted candidates, including whether
searches were truncated. Absence within a bounded search is not proof of
biological absence. The model cannot select exact breakpoint paths among
identical assessed profiles or resolve poorly connected strong junctions.

## Saved-data validation

```bash
python -m validation.validate_local_profile_fit \
    --bundle sim_1502_coherent_validation_dg30bdms.zip \
    --min-segment-bp 1000 10000 50000 \
    --confirm-single-architecture-model \
    --out /path/to/new/output
```

The input is a live coherent-port validation archive, not preview-only
counts. Both previously saved native and reference-run candidate reports
are regenerated for all scenarios. The validator audits the numerical fit
independently using exact rational arithmetic derived from the matched base
counts, lengths and primitive integer profiles. It verifies proportional
membership witnesses and rank order. It reads no BAM, no ground-truth
coordinates, no other caller result. Source depth and read-key inventories
are from the prior live replay; they are not independently fetched here.

Output includes `manifest.json`, `summary.tsv`, `profiles.tsv`,
`candidates.tsv`, and detailed `fit_*bp_min_*bp.json` reports including
observations, profile predictions, membership and junction usage. All
thresholds and topologies remain separate; losses from different graph
partitions should not be compared as calibrated model-selection statistics.

## Initial saved sim_1502 evaluation

At 20 bp coherent-port tolerance all three declared minimum-length settings
retain the same 18 long segments and give the same four circular profiles.
The 12 candidates with two occurrences of the high-depth locus share the
best assessed multiplicity ratio, with relative RMS residual about 1.035%.
The triple-copy, single-copy and small standalone-circle profiles have
relative RMS residuals about 19.497%, 30.879% and 74.217%, respectively.
This is rank of a conditional profile from sequencing evidence, not a unique
architecture call. It does not repair the missing connectivity of highly
supported alternative junctions or independently verify true breakpoints.
The observed output on this one development case is not generalisation
validation; retain the settings for held-out simulated tests.
