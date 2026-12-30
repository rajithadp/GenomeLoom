<p align="center">
  <img src="genomeloom/assets/genomeloom_logo.png" alt="GenomeLoom logo" width="128">
</p>

<h1 align="center">GenomeLoom</h1>

<p align="center"><strong>Explore genomic architecture</strong></p>

<p align="center">
  Interactive long-read genome visualization, amplified DNA analysis and structural interpretation.
</p>

<p align="center">
  <a href="LICENSE"><img alt="MIT licence" src="https://img.shields.io/badge/license-MIT-0F766E"></a>
  <a href="pyproject.toml"><img alt="Python 3.10+" src="https://img.shields.io/badge/Python-3.10%2B-2563EB"></a>
  <a href="docs/VALIDATION_STATUS.md"><img alt="Research software" src="https://img.shields.io/badge/status-research%20software-64748B"></a>
</p>

<p align="center">
  <a href="#quick-start">Quick start</a> ·
  <a href="#workspaces">Workspaces</a> ·
  <a href="docs/README.md">Documentation</a> ·
  <a href="docs/VALIDATION_STATUS.md">Validation</a> ·
  <a href="https://github.com/rajithadp/GenomeLoom/issues">Issues</a>
</p>

![GenomeLoom example showing genomic copy number, SV junctions, genes and methylation across two windows](docs/overview.png)

GenomeLoom brings copy number, structural variation, gene annotations, phased methylation and candidate amplification structures into a local-first Streamlit workspace. Run it on your own computer or trusted research infrastructure; no hosted analysis service is required.

## Workspaces

| Workspace | Explore | Inputs |
| --- | --- | --- |
| **Genome viewer** | Multi-window copy number, structural-variant junctions, gene annotations, coverage and phased methylation. | ONT EPI2ME human/somatic variation outputs or supported VCF, BED, bedGraph, bedMethyl and annotation files. |
| **ecDNA analysis** | Experimental discovery and bounded circular/open graph candidate generation, saved results, evidence inspection and optional external Decoil workflow. | Indexed coordinate-sorted ONT BAM, prepared graph or compatible saved results. |
| **Amplicon Explorer** | Imported and caller-native path visualisation, graph inspection, annotations, comparison and report export. | Supported AmpliconArchitect, CoRAL or Decoil outputs. |

The three workspaces have distinct input requirements. Candidate graph closure and caller reports are not proof of physical ecDNA localisation.

## Quick start

For the actively developed ecDNA features, use the development branch in a Linux or WSL environment (Git and Conda required). The published package or main branch may lag the experimental development branch.

```bash
git clone --branch feature/ecdna-explorer https://github.com/rajithadp/GenomeLoom.git
cd GenomeLoom
conda env create -f environment.yml
conda activate genomeloom
```

If you already have this environment, activate it rather than recreating it. Optional dosage algorithms use SciPy (`python -m pip install -e '.[dosage]'`).

Generate a small invented dataset and start the application:

```bash
genomeloom-demo test_data SAMPLE
genomeloom
```

Open the local address displayed in your terminal, usually `http://localhost:8501`. Choose **Genome viewer**, set **Source** to **Output folder**, enter `test_data`, and select `SAMPLE`.

For a no-data reconstruction example, choose **ecDNA analysis → GenomeLoom reconstruction → Invented example** and select **Generate circular candidates**. The example is synthetic and provides no biological validation. From Home, **Try a reconstruction example** takes you directly to this workflow.

## Use your own data

### Genome viewer

Select an EPI2ME `wf-human-variation` or `wf-somatic-variation` output folder, or upload individual supported files. Add gene annotations and methylation tracks where available. Use a consistent sample and reference assembly. Choose regions and click features to navigate. See the [user guide](docs/USER_GUIDE.md).

### ecDNA analysis

For a local coordinate-sorted, indexed ONT whole-genome BAM, opt in to file-access analysis mode on your own machine:

```bash
GENOMELOOM_ENABLE_ANALYSIS=1 genomeloom --server.address 127.0.0.1
```

Choose **ecDNA analysis → Automatic analysis (GenomeLoom)**, declare sample, BAM and assembly, confirm the inputs, then review the discovered regions and candidates. Keep the BAM index accessible. For raw FASTQs, perform alignment, sorting and indexing before using the BAM workflow. Do not enable privileged local-file access on a public or untrusted shared server. See the [technical reference](docs/TECHNICAL_REFERENCE.md) for separate advanced and experimental protocols.

### Amplicon Explorer

Choose **Amplicon Explorer → Explore → Reconstructed paths** to start with an invented example or inspect supported reconstructed paths. **Native & compare → Native reconstructions** supports existing caller-native AmpliconArchitect, CoRAL and Decoil outputs. Inspect the declared reference and coordinate system before comparing tools. Imported results are not independently validated by this viewer.

## Research status

GenomeLoom's automatic candidate generation is experimental. It does not establish physical circularity or extrachromosomal localisation. Detection depends on coverage, graph connectivity, read evidence and declared search limits; missing candidates do not prove absence. Amplified linear DNA can produce closed graph walks. The software is not intended for clinical decision-making.

See [validation status](docs/VALIDATION_STATUS.md) for frozen external-template benchmarks, negative-control findings and limitations, and [validation utilities](validation/README.md) for research scripts. Passing software tests and reproducing a saved graph are not independent biological validation.

## Repository guide

```text
GenomeLoom/
├── genomeloom/        application, plotting and analysis modules
├── docs/              user guides, method descriptions and research status
├── tests/             software regression and unit tests
├── validation/        research validation and benchmark scripts
├── environment.yml    Conda environment
├── pyproject.toml     package metadata and dependencies
└── CITATION.cff       citation metadata
```

- [Documentation index](docs/README.md)
- [User guide](docs/USER_GUIDE.md)
- [Technical reference](docs/TECHNICAL_REFERENCE.md)
- [Validation and benchmarking](validation/README.md)
- [Changelog](CHANGELOG.md)
- [Report an issue or suggest an improvement](https://github.com/rajithadp/GenomeLoom/issues)

To run the regression suite in the GenomeLoom environment:

```bash
python -m pytest -q
```

Keep large or sensitive datasets and generated benchmark outputs outside the Git checkout. Record checksums, versions and exact commands when sharing research results.

## Citation and licence

Developed by Rajitha Don. Cite the software using [CITATION.cff](CITATION.cff) and record the precise version or Git commit used in your analysis. Released under the [MIT licence](LICENSE).
