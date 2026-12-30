# Research and validation status

GenomeLoom is research software. The viewer and imported-path inspection tools are distinct from the experimental candidate-generation methods. A closed graph traversal is a hypothesis; it does not demonstrate physical extrachromosomal localisation. Open candidates are graph walks, not verified molecular ends.

## External-template evaluation v1 (frozen development snapshot)

This evaluation used commit `540ea8220e8e19db335381aa2121b26cddca683d`, 30 published Decoil simulation templates sampled across 24 topology classes, newly generated PBSIM2 R94-model reads, a shared reduced GRCh38-derived reference and six negative controls (three background-only and three amplified linear). It is not a reproduction of the published Decoil read set, a whole-genome performance estimate, a head-to-head caller comparison, or a clinical validation. Predictions were sealed before scoring against the simulation truth.

| Frozen method | Matching circular architectures (10 bp) | Circular hypotheses | Matching junctions (10 bp) |
| --- | ---: | ---: | ---: |
| Linked full | 19/30 | 2,207 | 152/160 |
| Linked review | 18/30 | 289 | 152/160 |
| Linked ambiguity-aware | 19/30 | 460 | 152/160 |
| Gap-augmented full | 19/30 | 2,207 | 152/160 |

At 50 bp, the full and ambiguity-aware inventories recovered 20/30 architectures and 155/160 junctions. The 10 bp full and gap-augmented inventory precision under the declared one-to-one architecture matching rule was 19/2,207 (0.86%); candidate lists are intentionally not calibrated probability calls. No background-only control emitted a circle, but all three amplified linear controls emitted circular graph hypotheses. No complete linear truth structure was matched (0/3). Three samples had incomplete observed hypotheses and three had no discovery regions; failures were retained.

The linked search was bounded to eight reference-run occurrences, three atom occurrences, 300 candidates and 100,000 expansions per graph search. Post-hoc inspection found nine positive truth architectures outside at least one of the first two bounds. The original unconditional scores above are unchanged; the in-bound subgroup is diagnostic only. At 50 bp, all 48 circular hypotheses in the full amplified-linear control inventories used variant junctions compatible with linear truth, demonstrating that local adjacency evidence alone is insufficient to identify physical topology.

The simulation inputs and sealed output archives are managed separately from the public code. Exact FASTQ replay requires the archived reads: the released PBSIM2 fork showed run-to-run sequence differences despite fixed seeds in smoke tests. Full reproducibility artifacts and any publication-level benchmark should be released with their immutable input checksums, scoring protocol and software versions.

See the source template archive ([Zenodo DOI 10.5281/zenodo.10785693](https://doi.org/10.5281/zenodo.10785693)), the [validation utilities](../validation/README.md), and the [experimental methods](README.md). Code changes made after observing this evaluation need a fresh frozen evaluation panel before making independent performance claims.
