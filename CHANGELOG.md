# Changelog

## Unreleased

- Add opt-in manuscript/presentation figure profiles and a checksummed publication figure package for the report-backed reconstruction viewer, with standalone HTML, full data JSON, editable Plotly JSON and an evidence-aware draft caption. Preserve trace geometry, selected path and report snapshots; export SVG via the plot camera. No analytical-engine or Genome Viewer changes.

- Extend the report-backed integrated visualisation into a coordinated reconstruction viewer with exact linear and circular tracks, audited graph-sequence copy-number replay (numeric axis or color ring), occurrence-specific highlight and focus, incident junction/annotation inspection and full data/HTML/SVG export. Retain repeated traversals, missing/negative CN statuses and all report evidence without recomputation. Native caller workspaces and the Genome viewer remain unchanged.

- Add a separate experimental ecDNA analysis workspace with local indexed ONT BAM/reference and pinned Decoil 2.0.2 preflight, detached worker, storage guards, cooperative stop, run provenance, native filtered-result import and circular/linear candidate inspection. No automatic installation, downloads or independent classification; local execution is explicit opt-in and not intended for shared servers; the original Genome viewer and advanced Amplicon Explorer remain separate. Worker regression uses invented fixtures, not a validated real-specimen caller run.

- Add an experimental independent GenomeLoom graph reconstruction prototype: bounded oriented closed-walk enumeration with nonperiodic repeats, canonical rotation/reverse-complement normalization, explicit search truncation, optional exact graph-chain compatibility and declared dosage ceilings. Add a separate graph-input UI and synthetic Cartesian-oracle validation; no raw BAM graph inference, fitted abundance or biological ecDNA calls.

- Unify plot styling across ecDNA analysis and Amplicon Explorer using the original Genome viewer color family. Stable chromosome colors, shared feature/evidence palettes, navy copy-number tracks and blue overlap heatmaps preserve exact geometry, data and status semantics; original Genome viewer colors are unchanged.

- Organize all 13 Amplicon Explorer views into four remembered sidebar sections; retain shared AA project/path state across independent caller workspaces and keep native display choices and loaded snapshots separate. Project actions queue navigation before widget construction. Enlarge circular diagrams, use exact angular widths and compact occurrence/orientation labels, and enable browser SVG export for reported-path topology plots. No scientific calculation or general Genome viewer changes.

- Add a native reconstruction workspace for AA, CoRAL and Decoil with proportional ordered circular/linear plots, original-coordinate viewing without inferred origin, separate caller-native abundance, complete occurrence export and explicitly declared selected-path cross-format canonical geometry and junction comparisons. The published Decoil toy replay and invented comparisons are separate; no real-specimen Decoil pairing, BAM scan, consensus or Genome Browser change.

- Add an integrated junction reconciliation workspace within cross-caller amplicon matching: same-stem selected-group source loading with graph checksum recheck, exact/near candidate links, compact tables and source-occurrence drilldown, alternate-origin replay, optional dataset-scoped BAM inspections and reproducible JSON/TSV export. Scope remains exploratory; original Genome Browser and default matching view unchanged.

- Add dataset-scoped junction evidence reconciliation with explicit retained-side to alignment-end conversion, exact coordinate scan reuse, separate near-coordinate inquiries, dataset-specific provenance, optional other-caller coordinate queries in the same BAM and within-dataset read-key overlap. Includes real geometry replay and separate invented indexed-BAM validation. No paired-end support, pooled evidence score, biological consensus or Genome Browser changes.

- Add bounded all-candidate junction proximity and coordinate-origin sensitivity with exact/near oriented and coordinate-near orientation-discordant categories, both endpoint mappings, source-transition lineage identities and independent Cartesian replay across declared windows. Preserve unassessed groups; no nearest assignment, inferred uncertainty, biological confidence score or origin selection.

- Add caller-independent exact oriented junction disagreement graphs, preserving source-qualified path incidence, repeated transitions, cyclic closure and caller-native abundance. Shared/caller-only/unassessed relationships have explicit exploratory scope. Includes independent source transition replay of previously validated AA–CoRAL overlap groups under both coordinate scenarios; no read support or consensus claim, no Genome Browser changes.

- Support explicit CoRAL `Path=` linear records alongside `Cycle=` records, retaining source labels and the original fields through unified architecture import and checking exact independent mixed-record inventory. Legacy AA source/sink and duplicate-ID checks remain in force.

- Add a caller-independent architecture snapshot engine for AA/CoRAL cycles and Decoil reconstructions, preserving native IDs, ordered occurrences, source checksums and separate abundance semantics. Explicit unresolved/assumed/user-attested origin declarations, reusable canonical geometry and junction occurrence representation; checksum-pinned real-inventory replay validator. General Genome Browser unchanged; no caller pairing or consensus.

- Add caller-native Decoil reconstruction and optional summary TSV import with exact source provenance, ordered fragment occurrences, compound IDs, explicit summary matching and length/abundance consistency checks. Includes a checksum-pinned published-example validation script. No coordinate-origin inference, AA copy-count conversion, or new reconstruction.

- Add an independent cross-caller amplicon matching view with a local two-folder workflow, complete pairwise similarity matrix, positive-overlap components, uncertainty and origin sensitivity, and reproducible JSON/TSV downloads. The view does not select a preferred caller or a physical molecule.

- Add bounded graph-footprint cross-inventory candidate matching with reciprocal coverage, exact interval union/intersection, complete Cartesian comparisons, positive-overlap components including unmatched and non-unique records, explicit origin and specimen-pairing declarations, and a preliminary AA–CoRAL replay validator. No forced assignment or biological consensus.

- Add bounded all-path architecture reconciliation, exact canonical equivalence classes retaining non-unique report records, complete pairwise overlap matrices, per-path candidate inventories and individual-pair drill-down. Explicitly label self-comparison, no reported paths and undefined junction overlap. No forced assignment or biological confidence score.

- Add exact normalized architecture comparison for two declared compatible reported paths, including collinear segmentation normalization, cyclic rotation and whole-path reversal invariance, distinct reference/multiplicity overlap and oriented junction occurrence metrics, and reproducible JSON export. No new reconstruction, confidence scoring or biological classification.

- Integrated multilayer path visualisation using a shared report snapshot, exact oriented fragment and annotation/classifier coordinates, structural junction occurrences and separately labelled optional BAM scan status. Layer visibility, hover, zoom, standalone HTML, figure data JSON and browser SVG export. No new reconstruction or biological classification.

- Unified amplicon dashboard with an amplicon-level classifier overview, selected-path geometry and a shared project path selector across the detailed analysis views. All-path graph/flow scope retained; changing paths invalidates path-dependent evidence snapshots without changing computational audits.

- Optional shared local amplicon project selector: bounded AA pair and classifier profile discovery, explicit pairing and coordinate declarations, reusable session inputs across the Explorer, and project selection provenance in reports. Manual workflows retained.

- Experimental Amplicon Explorer: import documented CoRAL/AmpliconArchitect cycle and linear path text, inspect ordered fragments and export TSV. This is a reconstruction viewer, not a de novo ecDNA caller.

- Accept rotated legacy AA linear paths while preserving source token provenance; distinguish interval-only files from malformed inputs.

- Accept headerless interval-only legacy AA files as no reported paths, without inferring reconstruction success.

- Experimental AA breakpoint graph import and standalone inspection, including source vertices, reported edge support, and loss-preserving edge exports.

- Experimental paired AA graph-to-path consistency checks with fragment tiling, oriented junction evidence, and TSV exports. No copy-number flow or biological validation is implied.

- Experimental copy-number flow diagnostics for structurally consistent paired AA input, with pooled capacity groups, residual and excess warnings, vertex balances and provenance-preserving TSV exports. No ecDNA calls or biological thresholds.

- Experimental path-relative GTF gene and BED interval annotations, with explicit coordinate origin and assembly matching, repeated/reversed fragment projection, unique reference coverage and TSV exports. No gene-integrity or enhancer-target inference.

- Experimental indexed-BAM breakpoint read evidence with explicit oriented endpoints, direct SA-link query-geometry filtering, deduplicated read keys, observed-partner diagnostics and auditable exports. No independent read realignment, variant calling, CRAM/VCF input, or ecDNA classification.

- Handle condensed SA-reported alignment spans with terminal net indels while retaining strict matched endpoints for actual BAM records; prefer matching detailed partner CIGARs and label SA-only geometry as approximate.

- Transfer selected discordant graph junctions and matched path occurrences (including circular closure) into the indexed BAM evidence scanner, with explicit coordinate origin, sample/assembly confirmation and graph/path provenance. No independent classification or full-path read validation.

- Inspect an individual candidate's retained alignment pair on its original query axis: reference strand colours, hatched SA-only spans, junction gap/overlap, full-read and zoomed views, detailed coordinates/CIGARs and selected-read provenance JSON. No new read alignment or full molecule inference.

## 0.2.0 (2026-12-13)

- GenomeLoom is now an installable Python package: `pip install` gives a `genomeloom` command (starts the app) and `genomeloom-demo` (writes a synthetic dataset). The modules moved into a `genomeloom/` folder.

## 0.1.0 (2026-12-13)

First tagged release.

- Copy-number segments with SV junctions drawn as arcs between breakpoints (gTrack/JaBbA style), multi-window views, and gene tracks with breakpoint-hit highlighting.
- Inputs: Sniffles2 and wf-somatic-variation (nanomonsv/Severus-style) SV VCFs, Spectre CNV VCFs or any CN BED, mosdepth depth (tumour/normal ratio supported), modkit bedMethyl, GENCODE GTF, UCSC cytobands.
- Whole-chromosome views: gene-density mode, widened short arcs, centromere and heterochromatin shading.
- Truth-set comparison tab: matched / not in truth / missed, precision and recall, click a row to zoom. Tested on the COLO829 truth set.
- Haplotype-resolved methylation: HP1, HP2, unphased, tumour and normal tracks, plus an HP1 − HP2 difference track. Tested on public HG002 data (allele-specific methylation at the KCNQ1OT1 imprinting control region).
- Arc ends attach to local coverage copy number when no CN segments are loaded; methylation lines break across stretches without data; the top panel is hidden when it has nothing to show.
- Tabix-indexed bedMethyl files are queried by region when `pysam` is installed.


- Profile eligible discordant junctions across a reported path with deduplicated oriented endpoint scans, occurrence/parallel-edge mapping, explicit unscannable and coverage states, bounded BAM inspection, provenance exports and selected-read visualisation. No full-path read phasing or ecDNA classification.

- Integrated amplicon evidence report: selected-path structural and annotation checks, all-path copy-number flow context, optional bounded BAM junction profiling, explicit unavailable states and portable HTML/JSON/TSV ZIP export. No composite confidence score or ecDNA call.

- Optional external AmpliconClassifier profile in integrated reports: exact user-confirmed amplicon/sample matching, independent reported flags and raw fields, provenance and explicit unavailable/ambiguous states. No new classifier or path-level assignment.

- Experimental external classifier feature browser: exact feature BED inventory and metadata import, reference interval plotting, optional original-path spatial overlap with explicit origin and standalone provenance JSON. No classifier path assignment; integrated report ZIP unchanged.

- Integrated report optionally includes sibling classifier feature BEDs and metadata with exact profile consistency, selected-path spatial overlaps, and full JSON/TSV provenance (schema 3 when enabled; schema 2 retained otherwise). Existing structural, flow and read evidence is unchanged.
