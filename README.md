# Count matrix integrity and cell identity in ambient RNA removal across droplet and well-plate platforms

Code and source data for

> **Count matrix integrity and cell identity in ambient RNA removal across droplet and well-plate platforms**
> Lukas Schroeder, Susanne Gerber, Nicolas Ruffini
> Preprint: [bioRxiv 10.64898/2026.04.08.717130](https://doi.org/10.64898/2026.04.08.717130)

We compared six tools for ambient RNA removal on six human-mouse cell mixtures and four datasets from blood and brain, generated with 10x Chromium and BD Rhapsody. Besides sensitivity and precision, we tested whether the corrected counts exceed the raw counts, how correction changes marker genes, cell labels and differential expression, and how much time and memory the tools need.

## Correction of version 1

The first version of this repository (tag `v1.0.1`) and of the preprint contained an error in the CellClear analysis: the corrected matrix was assigned to the genes in the wrong order. The statement that CellClear adds or replaces counts was therefore wrong. After correction, CellClear added no counts in any dataset. It removed 19–50% of all counts, most of them not ambient RNA in the human-mouse mixtures. The error was also reported independently in [pull request #1](https://github.com/luschroed/Benchmarking/pull/1).

## Main results

- CellBender combined high sensitivity (94%) and precision (99%) on the human-mouse mixtures.
- SoupX and DecontX removed less ambient RNA (66% and 53%). Neither they nor CellBender or scCDC added counts.
- scAR added counts in every dataset (16–32% of raw counts), and about 12% of its cell labels differed between identical runs.
- CellClear removed counts with low precision (6%).
- DecontX, SoupX, scCDC and scAR can also be run without the raw count matrix.
- We recommend correcting each library separately and checking the corrected matrix for added counts and changed labels.

## Tools

| Tool | Version | Method | Raw matrix |
|---|---|---|---|
| [CellBender](https://github.com/broadinstitute/CellBender) | 0.3.0 | variational autoencoder | required |
| [SoupX](https://github.com/constantAmateur/SoupX) | 1.6.2 | global contamination fraction | optional |
| [DecontX](https://github.com/campbio/decontX) | 1.8.0 | Bayesian mixture model | optional |
| [scCDC](https://github.com/ZJU-UoE-CCW-LAB/scCDC) | 1.4 | correction of selected genes | not used |
| [scAR](https://github.com/Novartis/scar) | 0.7.0 | variational autoencoder | optional |
| [CellClear](https://github.com/WhiteRabBio/CellClear) | 0.0.3 | matrix factorization | required |

## Datasets

| Dataset | Platform | Source | Cells |
|---|---|---|---|
| hgmm 1k, 5k, 6k, 10k, 12k, 20k | 10x Chromium | [10x Genomics](https://www.10xgenomics.com/datasets) | 1,059 – 14,776 |
| PBMC (10x) | 10x Chromium | [10x Genomics](https://www.10xgenomics.com/datasets) | 38,720 |
| PBMC (BD) | BD Rhapsody | [GSE310996](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE310996) | 282,809 |
| WBC (BD) | BD Rhapsody | [figshare 23499192](https://doi.org/10.6084/m9.figshare.23499192.v1) | 124,040 |
| PFC (nuclei) | 10x Chromium | [GSE168408](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE168408) | 162,533 |

The file names of the 10x datasets are listed in Table 3 of the manuscript.

## Getting started

- **Redraw figures without downloading data:** Figures 1B, 2, 5 and 6 only need the tables in this repository. Create the environment `Environments/analysis.yml`, open the notebook in `Analysis/` and run it.
- **Repeat the correction with a tool:** the notebooks in `Processing/` download the public datasets. Create the environment `Environments/benchmarking.yml` and start with the `uncorrected` notebook.
- **Find the code behind a figure or table:** see the lists in [Analysis/README.md](Analysis/README.md).

## Structure

```
Processing/     quality control, correction with each tool, annotation (one notebook per tool)
Analysis/       figures, tables, additional analyses and source data (see Analysis/README.md)
Environments/   conda environments and R package versions
```

The processed `.h5ad` files are too large for this repository. They are written by the notebooks in `Processing/`.

## Authorship of the code

Lukas Schroeder wrote the notebooks in `Processing/` and `Analysis/hgmm_analysis.ipynb`. The figure notebooks build on the versions that Nicolas Ruffini wrote for the first submission. He also ran and checked the additional analyses for the revision. A large language model (Claude, Anthropic) helped to write and revise the figure notebooks and the scripts in `Analysis/`.

## Citation

Please cite the preprint above. The code is archived at Zenodo: [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.19348468.svg)](https://doi.org/10.5281/zenodo.19348468)

## License

GPL-3.0, see [LICENSE](LICENSE).
