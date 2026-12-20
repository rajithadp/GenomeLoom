# Joint architecture depth allocation (experimental)

The relative dosage ceiling assumes that one architecture can use all of the
observed signal on its fragments. Joint allocation instead accounts for the fact
that multiple candidate paths may use the same segments, including repeated
occurrences. This is a new optional analysis after relative dosage measurement;
the existing reconstruction, discovery settings, candidate IDs, graph, coverage
filters, and Genome Viewer are unchanged.

Install the optional solver: `python -m pip install 'scipy>=1.10'`.
For an editable installation of GenomeLoom, `python -m pip install -e '.[dosage]'`
is also supported. No proprietary software or external ecDNA caller is invoked.

## Conditional model

For each assessed graph segment s, use the relative primary depth R_s and
reference length L_s from the matched-filter dosage report. Let A_sc count how
many times architecture c traverses s. Let x_c be a nonnegative abstract
coefficient in baseline-depth equivalents. Solve

    maximize sum_s L_s (A x)_s
    subject to A x <= R, x >= 0.

The solution is a maximum *allocated signal* under a noiseless, common-scale
depth budget. It is not a likelihood or an estimate of actual architecture
abundance. The unallocated signal R - A x is recorded without assuming it is
normal chromosomal background. The zero allocation is always feasible. No
over-allocation penalty, fixed background copy number, or arbitrary selection
of a sparse biological solution is introduced.

Report circular-only, open-only, and joint maxima relative to the same total
sum_s L_s R_s for **all assessed selected graph segments**, including those
outside any candidate. The selected span is not the whole genome. Differences
across samples are not comparable measures of detection performance. Even
within one sample, a larger maximum does not establish physical topology:
the bounded search, graph geometry, segmentation, depth and model inventory
can all influence the result.

For the joint model, impose an additional minimum-allocated-signal constraint
(default 99% of the joint maximum; user declares 90–100%). Minimize and maximize
each profile-group coefficient sum separately over this feasible region. A
nonzero minimum is conditional on this extra objective requirement and on the
explored inventory, not evidence that the molecule exists. Endpoints of different
ranges need not be jointly attainable. Coefficients and group sums are in
baseline-depth equivalents, *not molecule copy numbers*. These ranges are not
statistical intervals.

Identical columns in the assessed multiplicity matrix are exactly pooled. If
there is more than one candidate in a group, depth alone cannot split its total:
each member can individually receive zero or up to the group maximum. Report
numerical rank and assessed-column count minus rank. Rank deficiency indicates
a linear ambiguity but does not by itself prove every optimal coefficient is
nonunique. Zero columns are explicitly unassessed, not estimated as zero. A
candidate with excluded fragments is only partially assessed. The default 1 kb
segment assessment threshold comes from relative dosage, not from this solver.

HiGHS via SciPy solves the linear programs with normalized depths and lengths,
explicit nonnegative bounds, and a checked numerical primal/dual certificate.
An example optimum in the export is an arbitrary mathematical witness, not a
selected reconstruction; small floating-point residuals may occur. All scenario
maxima use the full assessed candidate inventory. Joint ranges are computed
only for at most 150 distinct nonzero profiles; larger inventories retain
maxima and explicitly unavailable ranges. A 60-second solver budget fails
closed on a non-optimal or invalid result.

No bias correction, purity/ploidy calibration, junction dosage, read-chain
likelihood or physical DNA localisation is inferred here. Never use these
outputs for biological or clinical classification.

## Validation without new sequencing

Use the saved dosage validation archives:

```bash
python -m validation.validate_joint_dosage --bundles \
  /path/to/COLO320DM_dosage_validation.zip \
  /path/to/GBM39HSR_dosage_validation.zip \
  --out /path/to/new_output_directory
```

This replays the matched-filter dosage from the saved graph, discovery and
measurement, independently builds the ungrouped multiplicity matrix and
optimizes it with a separate solver method. It checks all assessed coefficient
ranges and the example signal allocation, not biological truth. No BAM scan is
performed. In the automatic analysis UI, first measure relative dosage and
then open **Joint architecture depth allocation**. The resulting JSON retains
the input dosage digest and solver settings.

### Initial saved-data replay

Exact-breakpoint data from the previously measured COLO320DM and GBM39HSR
ONT WGS alignments (GRCh37), using the 1 kb minimum assessed segment size
and 99% joint optimum fraction:

| Sample | Circular-only maximum allocated signal | Open-only | Joint | Joint assessed-column rank |
| --- | ---: | ---: | ---: | ---: |
| COLO320DM | 16.880% | 54.201% | 59.379% | 6 / 23 |
| GBM39HSR | 86.714% | 47.727% | 88.232% | 7 / 39 |

All scenario maxima and all computed individual/group ranges agreed with the
ungrouped independent LP replay. GBM39HSR has two unassessed short segments
(1 and 2 bp); COLO320DM has none. Notice that the HSR model actually has the
larger circular-only allocated fraction. This is a useful counterexample to
any interpretation of graph-cycle allocation as a physical ecDNA classifier,
not proof of a performance improvement over external callers. The model
does not assign ecDNA or HSR labels.
