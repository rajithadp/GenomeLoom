# GenomeLoom

**Explore genomes and reconstruct candidate extrachromosomal DNA (ecDNA) structures in an interactive browser.**

GenomeLoom helps researchers inspect genomic changes, including amplified regions in cancer, without writing plotting code. It combines an interactive genome viewer with a separate, experimental ecDNA analysis workspace.

![GenomeLoom genome viewer showing copy number, structural variants and gene annotations](docs/overview.png)

## Choose what you want to do

| Workspace | What you can do | What you need |
| --- | --- | --- |
| **Genome viewer** | Explore copy number, structural variants, genes and methylation. | Existing analysis tracks, such as VCF, BED, bedGraph or bedMethyl files, or an EPI2ME output folder. |
| **ecDNA analysis** | Automatically discover amplified regions and reconstruct candidate circular structures with GenomeLoom. | A coordinate-sorted Oxford Nanopore whole-genome BAM and its BAI index. |
| **Amplicon Explorer** | Visualize and compare reconstructions produced by other tools, such as AmpliconArchitect, CoRAL or Decoil. | Supported reconstruction files from those tools. |

You can use all three workspaces for the same sample, or use the Genome viewer on its own. The workspaces currently load their inputs separately; shared sample navigation is planned.

## Install GenomeLoom

The easiest way to try the latest experimental ecDNA features is to install from the development branch using Conda on Linux or Windows Subsystem for Linux (WSL). Install [Conda](https://docs.conda.io/projects/conda/en/latest/user-guide/install/index.html) and Git first.

```bash
git clone --branch feature/ecdna-explorer https://github.com/rajithadp/GenomeLoom.git
cd GenomeLoom
conda env create -f environment.yml
conda activate genomeloom
```

If you already have this repository and environment, use your existing installation instead of creating them again. Published package releases may not contain the latest development-branch features.

## Try it without your own data

From the GenomeLoom folder, generate a small invented dataset and start the app:

```bash
genomeloom-demo test_data SAMPLE
genomeloom
```

Open the local browser address shown in your terminal (usually `http://localhost:8501`).

1. Select **Genome viewer** from the sidebar.
2. Set **Source** to **Output folder** and enter `test_data`.
3. Choose `SAMPLE`, then explore the plot. Click a feature to navigate to its genomic region.

To try reconstruction without downloading sequencing data, switch to **ecDNA analysis → GenomeLoom reconstruction** select **Invented example**, then click **Generate circular candidates**. The example is a demonstration, not a real biological result.

## Use your own data

### Genome viewer

Open **Genome viewer** and choose an existing EPI2ME `wf-human-variation` or `wf-somatic-variation` output folder, or upload individual supported files. Add gene annotations or methylation tracks when available. Use tracks from the same sample and reference assembly. Enter the regions you want to inspect and click features to zoom.

[See the step-by-step genome viewer guide](docs/USER_GUIDE.md)

### ecDNA analysis

If you have an indexed, coordinate-sorted ONT whole-genome BAM, you can run GenomeLoom's automatic analysis without specifying a genomic region or installing an external ecDNA caller.

Start the app locally with file access enabled:

```bash
GENOMELOOM_ENABLE_ANALYSIS=1 genomeloom --server.address 127.0.0.1
```

1. Choose **ecDNA analysis → Automatic analysis (GenomeLoom)**.
2. Enter your sample name, local BAM path and reference assembly (GRCh37 or GRCh38). Keep the `.bai` index beside the BAM.
3. Confirm that the input and reference match, then select **Discover and reconstruct candidates**.
4. Review the discovered amplified regions and any reconstructed candidates. Inspect circular or linear views and download the evidence reports.

Keep the local session open during processing. GenomeLoom reads the BAM from your computer; you do not need to upload a large file to a server. Use this file-access mode only on your own machine, not a public or shared server.

If you have only raw FASTQ reads, align them first and create a sorted, indexed BAM. FASTQ alignment is not yet built into this workflow. The optional Decoil route and manual regional reconstruction are documented in the technical reference.

### Amplicon Explorer

Choose **Amplicon Explorer** to inspect existing reconstruction files. Use **Explore → Reconstructed paths** to start with a synthetic example or import supported AA/CoRAL cycles, or **Native & compare → Native reconstructions** for supported AA, CoRAL and Decoil inputs. The workspace also offers graph inspection, annotations, comparison and report export. It does not require running these callers again.

## Research status

GenomeLoom's automatic reconstruction is experimental and intended for research use, not clinical diagnosis. It independently generates circular candidates from aligned reads; it does not establish that a candidate is physically extrachromosomal. A missing candidate does not prove that ecDNA is absent. The search uses bounded region selection and graph traversal, and some structures may be missed. Independent biological accuracy and comparative performance are still being evaluated.

## Documentation and support

- [Genome viewer user guide](docs/USER_GUIDE.md) — walkthroughs, data formats and examples.
- [Technical reference](docs/TECHNICAL_REFERENCE.md) — analysis methods, input specifications, limitations, validation, advanced workspaces and developer instructions.
- [Release notes](CHANGELOG.md)
- [Report a problem or suggest a feature](https://github.com/rajithadp/GenomeLoom/issues)

## Citation and license

Developed by Rajitha Don. If you use GenomeLoom in your research, please cite the software using [CITATION.cff](CITATION.cff) and record the version or Git commit used. GenomeLoom is released under the [MIT license](LICENSE).

[Validation and benchmarking scripts](validation/README.md)
