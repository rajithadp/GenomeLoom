# Open saved ecDNA analysis results

Run the analysis once on a workstation, HPC server or Kaggle. Then use
GenomeLoom on your own computer to explore the saved **candidate report**
without transferring the sequencing data.

1. Save or download a GenomeLoom-generated candidate JSON report or validation ZIP.
2. Start GenomeLoom locally. Choose **ecDNA analysis → Open saved GenomeLoom results**.
3. Choose the file. If it is a ZIP, choose a reconstruction scenario (for
   example, `expanded_report_5bp.json`).
4. Click **Open saved results**. Choose a candidate and switch between circular
   and linear views. Open the saved regional evidence table or the circular vs
   open architecture comparison, and download the selected fragments if desired.

No BAM, BAI, FASTQ, reference FASTA, external caller, or enabled local analysis
permission is required. The report's sample name and assembly are displayed
as saved, not selected again.

## Supported inputs

- A GenomeLoom generated candidate JSON (including regional, automatic,
  adaptive and prepared-graph results).
- A ZIP containing `report_<tolerance>bp.json` (breakpoint validation),
  `expanded_report_<tolerance>bp.json` (adaptive/expanded validation),
  `reconstruction_report.json`, `exact_reconstruction.json`,
  `live_automatic_reconstruction.json`, `original_replay.json`,
  `expanded_reconstruction.json`, or `genomeloom_generated_candidates.json`.
  Nested folders are supported, and the archive is not extracted.
  If a candidate JSON has a different filename, upload the JSON directly.

Maximum upload: 64 MiB. Maximum selected JSON: 32 MiB. Maximum archive
members: 128. Only the chosen candidate JSON is read, not coverage tables
or other companion results. Discovery-only JSON, native external caller
reports and standalone dosage results are not reconstruction reports.

## What is checked?

GenomeLoom replays the saved, bounded graph search and checks the graph
digest, candidate geometry, ordered-chain compatibility and search inventory
against the stored report. For regional results it checks the saved region
plan and basic consistency of the accepted junction, segment depth and chain
inventories. Original sequencing paths in the report are never opened.
A modified or unsupported graph report is rejected, rather than silently
reconstructed with new settings.

This is an **offline consistency check**, not authentication of the report,
independent verification of read support or biological validation. Graph
alternatives and relative support observations are exploratory. A closed
graph walk does not establish physical ecDNA localisation. Live BAM dosage
measurement and automatic discovery are not performed in this view.
