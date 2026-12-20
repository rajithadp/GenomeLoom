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

The module is opt-in via Python or the validation command. It does not change
the Streamlit workflow, original discovery defaults, graph evidence policy,
candidate-generation limits, dosage or classification.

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
