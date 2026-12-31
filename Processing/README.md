# Processing

This directory contains notebooks for applying each ambient RNA removal tool to all datasets.
Notebooks output processed `.h5ad` files consumed by the `Analysis/` notebooks.

The dataset is selected in the first code cell of every notebook. The stored outputs show the dataset that was processed last.
All runs of the benchmark were done on CPUs. The GPU runs are in `Analysis/gpu_test/`.

Run the `uncorrected` notebook first for each dataset type to generate the baseline object.

## hgmm datasets (6 datasets, 1k–20k cells)

| Notebook | Tool / purpose |
|---|---|
| `hgmm_uncorrected.ipynb` | Baseline — no correction applied |
| `hgmm_cellbender.ipynb` | CellBender correction |
| `hgmm_soupx.ipynb` | SoupX correction |
| `hgmm_decontx.ipynb` | DecontX correction |
| `hgmm_sccdc.ipynb` | scCDC correction |
| `hgmm_scar.ipynb` | scAR correction |
| `hgmm_cellclear.ipynb` | CellClear correction (genes are matched by name, see the correction note in the main README) |

## Complex tissue datasets (PBMC 10x, PBMC BD Rhapsody, WBC BD Rhapsody, PFC snRNA-seq)

| Notebook | Tool / purpose |
|---|---|
| `complex_uncorrected.ipynb` | Baseline — no correction applied |
| `complex_cellbender.ipynb` | CellBender correction |
| `complex_cellbender_per_donor.ipynb` | CellBender on each of the 23 PFC donors separately |
| `complex_soupx.ipynb` | SoupX correction |
| `complex_decontx.ipynb` | DecontX correction |
| `complex_sccdc.ipynb` | scCDC correction |
| `complex_scar.ipynb` | scAR correction |
| `complex_cellclear.ipynb` | CellClear correction (genes are matched by name, see the correction note in the main README) |

## Environment requirements

All notebooks were run in the environment `Environments/benchmarking.yml`. SoupX, decontX and scCDC have to be installed in R, see `Environments/README.md`.
