# Ordered-chain-compatible depth allocation (experimental)

This optional analysis follows matched-filter primary relative dosage. It uses
GenomeLoom's independently generated circular and open candidates and exact
oriented ordered-chain assignments. Neither discovery nor graph construction,
read filters, path search bounds, candidate IDs, existing depth-only allocation,
imported caller interpretation or the Genome Viewer are changed.

The input is one confirmed BAM graph report and its corresponding relative
dosage snapshot. The graph and circular candidate report are replayed; open
candidates and ordered-chain compatibility are recomputed. Source BAM header
and file stamps, graph geometry, chain records, segment multiplicities and
candidate inventories must agree. The saved-archive validator additionally
replays the original discovery and matched primary measurements.

## Conditional model

Let A_sc be the occurrence count of an assessed segment s on candidate c;
R_s its measured relative depth; and L_s its reference length. Nonnegative
coefficients x_c have units of baseline-depth equivalents. Exclude columns
that have no assessed segment (their coefficients cannot be bounded by depth).
Keep all assessed segments even when no candidate uses them. As in the
depth-only model, require A x <= R and maximize D(x) = sum_s L_s (A x)_s.
Let D* be the maximum.

Let H_hc be 1 if candidate c contains the **complete ordered oriented chain h**
(including junction identity, rotation/reverse compatibility for circular
paths, and no wrapping for open paths), otherwise 0. Circular chain
compatibility can span repeat laps in the mathematical walk. This is not a
claim that a physical circular molecule was directly observed.

Define U_h = max H_h x with x >= 0 and A x <= R. This is a standalone
compatible coefficient-mass ceiling, not an expected number of sequencing
reads. A candidate contributes its coefficient once to each compatible chain,
even if the chain embeds more than once. Several chains can be compatible
with the same coefficient simultaneously; their masses must not be added as
independent read counts or molecules.

For chains with known compatibility and a positive, numerically resolvable
ceiling, solve a max-min linear program:

    maximize t
    subject to
      x >= 0
      A x <= R
      D(x) >= depth_fraction * D*
      H_h x >= t * U_h  for each included h
      0 <= t <= 1

The default depth_fraction is 0.99 (choose 0.90–1.00).
The common fraction t* indicates how much of every included chain's own
standalone compatible-mass ceiling can be simultaneously attained in this
conditional near-maximum-depth mixture. It is not a percentage of reads
explained, an accuracy statistic, a probability, or a measure of ecDNA
abundance. The max-min choice treats each distinct constraint equally. The
read-key counts remain descriptive: the report does not include per-read
global responsibility or a calibrated model of detection, sequencing length
or bias. Never multiply a candidate coefficient by the support count or
treat the same read as independent evidence across chained constraints.

At a second declared fraction (default 0.99, range 0.90–1.00) of t*, report
per-chain compatible-mass ranges before and after the common constraint, plus
feasible candidate coefficient ranges. Endpoints are individually optimized,
not simultaneously realizable. If t*=0, the extra common floor does not tighten
the prior depth constraints. Group only candidates with identical assessed
segment multiplicities AND identical ordered-chain compatibility vectors;
report pooled range and per-member marginal ranges, without forcing a split.
A positive minimum is conditional on both chosen objective floors and the
explored inventory, not evidence that a physical molecule must exist.

Chains with no explored matching candidate, no matching depth-assessed
candidate, unassessed compatibility or zero/numerically tiny standalone
ceiling remain visible and are not included in the max-min objective.
Ceilings <= 1e-6 times the maximum assessed relative depth are explicitly
marked zero or numerically small, not interpreted as biological absence.
Partial fragment coverage remains partial. If no eligible chain is available,
report the depth-only optimum but no chain-conditioned ranges. Distinct chain
profiles above 150 exceed the solver budget; candidate profile counts above
150 retain the objective and chain ranges but not candidate/group ranges.
A 60-second solver budget fails closed on non-optimal/invalid solutions.
The existing checked normalized SciPy HiGHS linear programs are reused.
Exported witness allocations are arbitrary feasible mathematical examples,
not unique reconstructions; numerical residuals may occur.

## Interface

After measuring relative dosage within **Automatic analysis (GenomeLoom)**,
open **Ordered read-chain and dosage allocation**. The user can set both
objective floors, calculate the model, inspect chain and candidate ranges, and
download the JSON. The depth-only joint model stays separately available.
SciPy is the existing optional dosage dependency.

## Independent saved-archive validation

Run from the repository root:

```bash
python -m validation.validate_chain_dosage --bundles \
  /path/to/COLO320DM_dosage_validation.zip \
  /path/to/GBM39HSR_dosage_validation.zip \
  --out /path/to/new_output_directory
```

The validator replays the saved graph, dosage and independent breadth-first
open-walk and flattened ordered-chain oracle. Then it builds the original
ungrouped candidate matrix in relative-depth units and solves an independent
interior-point LP for each objective and range. It checks group membership,
example allocation and JSON roundtrip. It does not scan BAM or estimate
biological performance.

### Initial replay (exact breakpoints, 99% depth and chain fractions)

| Sample | Included chains | Multi-transition chains | Depth-only profiles | Depth + chain profiles | Joint depth optimum | Common ceiling fraction |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| COLO320DM | 6 | 0 | 20 | 20 | 59.379% | 14.672% |
| GBM39HSR | 8 | 0 | 20 | 30 | 88.232% | 2.742% |

All observed chains in these two snapshots contain a single transition.
They establish compatibility with individual junctions, **not** ordered
multi-junction phasing. Multi-transition and cyclic-repeat matching is
tested on synthetic graphs. The GBM39HSR chain profiles distinguish some
candidate columns that depth alone cannot distinguish; the joint matrix
remains rank deficient in both samples. No topology or biological superiority
claim follows from this calculation.

Depth-floor sensitivity of the common objective (chain range fraction fixed
at 99%):

| Minimum depth optimum fraction | COLO320DM | GBM39HSR |
| ---: | ---: | ---: |
| 90% | 29.942% | 13.660% |
| 95% | 22.680% | 8.191% |
| 99% | 14.672% | 2.742% |
| 100% | 12.022% | 0.954% |

This illustrates how an explicitly chosen depth constraint changes the
compatibility tradeoff; do not use the values or a threshold as a physical
ecDNA/HSR classifier. The selected candidate inventory, alignment quality,
regional bounds, segmentation, depth exclusions and observed chain set
all affect these values. The HSR sample is not a pure mathematical
non-circular control. Separate truth data and richer reads are required.
