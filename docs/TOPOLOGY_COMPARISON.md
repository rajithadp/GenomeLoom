# Experimental circular/open topology comparison

This optional analysis is available under **Circular vs open architecture
comparison** inside the generated-candidate results of the ecDNA Analysis
workspace. It works for prepared graphs, manual BAM reconstruction and
automatic BAM reconstruction. Click **Compare graph topologies** to run it.
The existing circular generator, input settings, candidate IDs, BAM scan,
assembly declarations, Genome Viewer and imported caller workspaces remain
unchanged.

## What it computes

Given a previously generated circular reconstruction report:

1. Replay the original circular graph engine and verify its original fields.
2. Identify exposed ports: segment boundaries with no incident junction in the
   declared graph. For BAM-derived graphs, indicate which exposed ports are at
   the declared selected-region boundaries.
3. Independently enumerate variant-containing oriented open walks from exposed
   entry ports to exposed exit ports. Allow repeat-containing alternatives,
   including tandem walks; retain reverse-equivalent paths once, without
   rotation or circular wrapping. Reference-only walks are excluded.
4. Use the same length, segment multiplicity, candidate and expansion bounds as
   the original circular search, with a separate budget. Keep truncation
   explicit. Every open path retains its ordered occurrence coordinates,
   junctions, endpoint ports and any supplied dosage-capacity ceilings.
5. For each original circle, identify explored open paths that contain an entire
   traversal (all junctions, including its closing junction, followed by a
   revisit of the starting oriented segment). This exact full-lap embedding
   is a structural ambiguity witness. A weaker comparison records open paths
   containing all of a circle's distinct variant-junction types, irrespective
   of order or multiplicity.
6. Compare the same ordered-chain records against both candidate sets using
   exact contiguous state/junction matches (both orientations; wrapping only
   for circular candidates). Report compatibility with both, one, neither, or
   not assessed due to the work bound. Do not assign reads to a candidate.

Open paths often need more fragment occurrences than circular paths, including
an extra occurrence to contain an entire lap and possibly flanking sequence.
Both graph partitioning and search bounds influence whether an open path
is generated. The report flags necessary fragment/repeat constraints that can
already exclude a full lap. Passing those constraints is not sufficient to
establish an embedding. This is intentionally a bounded comparison, not a
complete enumeration of physically possible chromosomes.

Exposed ports may be consequences of a sampled region ending or missing
junction evidence; they do not establish true molecular ends. An open walk or
a full-lap embedding does not establish an HSR. A circle with no explored open
alternative does not establish ecDNA. Chain records are compatible graph
constraints, not independently assigned reads. Copy number, purity, ploidy,
mappability, mixture fitting and molecule-level localisation are not inferred.
The independent report always marks physical localisation as **Not assessed**.

## Reproducible validation without a BAM

Run the following using the two saved breakpoint sensitivity archives:

```bash
python -m validation.validate_topology_competition \
    --bundles /path/to/COLO320DM_breakpoint_validation.zip \
              /path/to/GBM39HSR_breakpoint_validation.zip \
    --out /path/to/new_topology_comparison_directory
```

The validator replays the original circular graph result and independently
enumerates the complete open-walk inventory using a separate breadth-first,
raw-port oracle. It checks ordered fragments, full-lap embeddings, variant-type
coverage, chain compatibility, and JSON roundtrip. It refuses to certify a
truncated search or an exhausted oracle budget. The input archives are not
modified; the output directory must be new.

Results on the two previously saved five-tolerance reports:

| Tolerance (bp) | COLO320DM circles | Open walks | Circles embedded in open walks | GBM39HSR circles | Open walks | Circles embedded in open walks |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 2 | 21 | 2 | 8 | 31 | 2 |
| 2 | 40 | 5 | 1 | 10 | 5 | 0 |
| 5 | 10 | 21 | 0 | 14 | 10 | 0 |
| 10 | 9 | 8 | 0 | 19 | 2 | 0 |
| 20 | 17 | 6 | 0 | 21 | 1 | 0 |

All ten saved-report open-inventory and embedding comparisons passed locally.
These values deliberately do not assign ecDNA or HSR labels. They demonstrate
graph-model ambiguity and sensitivity to segmentation/tolerance, motivating
future read-depth calibration, copy-number constraints, independent benchmark
truth and explicit mixture comparisons. No default tolerance has changed.
