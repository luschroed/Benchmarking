# Analysis

All notebooks and scripts are run from this folder. They look for the processed `.h5ad` files in the folder given by the environment variable `BENCH_DATA` (default: `data/`), with one subfolder per dataset, for example `pfc/PFC_soupx_processed.h5ad`. The raw matrices are expected in `gpu_test/data/`.

The tables behind all figures are included, so Figures 1B, 2, 5 and 6 can be drawn without the `.h5ad` files.

The logs in `data/*/*_resource_usage.csv` were recorded about once per second. Long logs are reduced to every 60th row here. Runtime and peak memory in the `*_resource_summary.csv` files come from the complete logs.

## Figures

| Notebook | Output | `.h5ad` needed |
|---|---|---|
| `PubMedFigure.ipynb`, `fig1b_source_data.py` | Figure 1B | no |
| `Figure_2.ipynb` | Figure 2, Table 2, Supplementary Figure 1, Supplementary Tables 1 and 2 | no |
| `Figure_3.ipynb` | Figure 3, Supplementary Figures 2–6, Supplementary Table 3 | yes |
| `Figure_4.ipynb` | Figure 4, Supplementary Table 4 | yes |
| `Figure_5.ipynb` | Figures 5 and 6, Supplementary Tables 6 and 9 | no |

The notebooks write each panel to `panels/`. `hgmm_analysis.ipynb` creates the tables in `figure2_data/`. Doublets flagged by Scrublet are excluded there.

## Additional analyses

| Script | Content | Output |
|---|---|---|
| `fig3_marker_enrichment.py` | marker counts per cell type (run before `Figure_3.ipynb`) | Figure 3A, B, Supplementary Data 2 |
| `supp_checks.py` | scAR capped at the raw counts, added counts without doublets, changes of subtypes | Supplementary Figure 1, Supplementary Data 4 and 5 |
| `supp_ari_leiden.py` | Leiden clusters before and after correction | Supplementary Figure 3 |
| `gpu_test/run_all_*.py` | CellBender and scAR on a GPU | Supplementary Table 6 |
| `gpu_test/compare_wbc_*.py` | repeated runs on WBC | Supplementary Table 5 |
| `decontx_no_background.py`, `soupx_background.py` | DecontX and SoupX with and without the raw matrix | Supplementary Table 7 |
| `soupx_profile_test.py`, `soupx_complex.py` | ambient profile used by SoupX | Supplementary Table 8 |
| `doublet_check.py` | influence of doublets | Supplementary Table 10 |
| `pfc_per_donor.py`, `scar_bd_per_sample.py`, `soupx_per_batch.py` | pooled and separate correction of libraries | Supplementary Table 11 |
| `de_analysis.py` | differential expression | Supplementary Table 12 |
| `cellbender_fpr.py` | CellBender with other values of `--fpr` and other seeds | Supplementary Table 13 |
| `supp_tables_pooling_de.py` | formats Supplementary Tables 11 to 13 | |

The scripts are not independent: `fig3_marker_enrichment.py`, `decontx_no_background.py`, `soupx_background.py` and `soupx_complex.py` also contain functions used by the others. Each script describes its usage, requirements and output at the top.
