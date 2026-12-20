# Experimental adaptive amplification discovery

The existing automatic workflow uses 100 kb primary-alignment depth windows,
a minimum depth of 3, fivefold median autosomal depth and a minimum 200 kb
seed. A short high-depth island may be diluted in its coarse window, or omitted
because it does not meet the minimum span.

This separate research module can scan 10 kb windows using the same bedcov
filters, then sum their base counts to replay the original coarse discovery.
Fine seeds consist of contiguous complete 10 kb windows meeting the original
threshold and not fully covered by the original padded selected regions. A
short terminal partial window is deliberately excluded from fine discovery.
The original coarse region selection is unchanged.

## Linkage screen

Each eligible original-region BAM record may point via its SA tag to an
alignment overlapping a fine seed. The seed then receives credit only when an
actual indexed record matches the same (read group, query name), reference
chromosome, start, end and strand. This screen uses MAPQ 20–254 and excludes
unmapped, secondary, duplicate, QC-failed and paired alignments. Supplementary
alignments are allowed. Repeated hints or geometries cannot multiply a read
key within a seed. Identifying data are not included in the exported ranking.

Seeds are ranked by descending verified distinct-read-key count, then hinted
read-key count, then unrounded depth and original rank. At least two verified
keys are required to consider a seed. Apply 20 kb padding, clipped to reference
bounds, and greedily add entire padded seeds without evicting any coarse
region or exceeding eight regions or five megabases of combined span. Touching
or overlapping selected intervals merge. Every seed receives an explicit
selection decision. This is one-hop expansion, not a genome-wide junction
caller or a recursive search.

## Running a research replay

From the repository root, with the original breakpoint-sensitivity archive
and an indexed BAM:

```bash
python -m validation.validate_adaptive_discovery \
  --bam /path/to/sample.bam \
  --bundle /path/to/breakpoint_validation.zip \
  --depth-bundle /path/to/multiscale.zip \
  --ranking /path/to/structural_seed_ranking.json \
  --out /path/to/new_output_directory \
  --confirm-bam
```

The optional depth archive contains the pilot notebook's
`depth_10kb.tsv` and `fine_scale_seeds.json`. Omitting `--depth-bundle`
performs a live 10 kb autosomal scan. Supplying `--ranking` checks every
saved ranking record against the live linkage screen. The default tolerances
0, 2, 5, 10 and 20 bp require corresponding reports in the original archive;
these are separate sensitivity scenarios, not a procedure for selecting an
optimal clustering tolerance. Original reports are replayed before each
expanded comparison. The script retains complete seed decisions, coverage,
expanded reports and a comparison table, including the number of generated
candidates overlapping selected fine seed cores. Such overlap by itself is
not evidence that a candidate represents a real molecule.

The module is opt-in via Python, the validation command, or the checkbox
**Also discover short amplified fragments (experimental)** in the Automatic
GenomeLoom analysis workspace. The standard 100 kb strategy remains the
default. The UI displays selected and omitted fine seeds, linkage diagnostics,
expanded regions and geometric candidate overlap. Downloads include the full
adaptive discovery JSON and the fine-depth TSV. The candidate report records
both the adaptive selection and the original coarse snapshot: relative dosage
uses the matched-filter 100 kb baseline and measures the expanded graph
segments. The graph evidence policy, candidate-generation bounds and dosage
calculation are unchanged. No physical classification is inferred.

## Limits

This resolution, padding and ranking policy were motivated by exploratory
findings in COLO320DM. Validate on additional positive and negative/HSR
samples and independent data before drawing performance conclusions.
Alignment depth can reflect repetitive or otherwise ambiguous mappings.
A matching SA/reference geometry is a weaker criterion than the existing
regional graph builder's reciprocal actual records and query geometry;
47 seed-linked read keys, for example, do not imply 47 supporting reads for a
specific accepted junction. Unlinked or budget-omitted seeds are unassessed,
not proven irrelevant. File stamps, header hash, sizes and exact saved replay
are not full-file sequence identity. A supplied fine depth table is replayed,
not verified by a second live depth scan. This method does not establish
physical ecDNA location or absence.

## Exploratory sample comparison

User-executed Kaggle replay logs at commit
`7476b9a5e88ea9b3810b8ee6e594cb57675f9353` reported the following outcomes
with unchanged adaptive parameters:

| Metric | COLO320DM | GBM39HSR |
| --- | ---: | ---: |
| Fine-scale windows | 288113 | 288113 |
| Additional fine seeds | 732 | 203 |
| Seeds with verified record linkage | 18 | 19 |
| Seeds meeting the linkage threshold | 5 | 5 |
| Original / expanded regions | 7 / 8 | 2 / 7 |
| Accepted additional-region junctions at 5 bp | 3 | 0 |
| Original / expanded circular candidate counts at 5 bp | 10 / 12 | 14 / 14 |
| Candidates overlapping selected fine seed cores at 5 bp | 2 | 0 |

Original baseline reports replayed exactly for both samples at 0, 2, 5, 10 and
20 bp. The GBM39HSR counts were unchanged after expansion at all five tested
tolerances, and none of its generated candidates overlapped a selected fine
seed core. Equal counts do not by themselves establish identical candidate
architectures. The COLO320DM pair at 5 bp uses both recovered connections to
the chr8 short fragment; the alternatives have the same segment and junction
multiplicities and compatible one-transition constraints. Neither is uniquely
resolved and neither is a full published-structure recovery. This two-sample
exploratory comparison does not estimate sensitivity or specificity, distinguish
HSR from ecDNA, or justify automatically choosing the 5 bp tolerance.
