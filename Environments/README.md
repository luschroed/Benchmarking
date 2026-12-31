# Environments

| File | Used for |
|---|---|
| `benchmarking.yml` | all notebooks in `Processing/` and `Analysis/hgmm_analysis.ipynb` (Linux workstation, CPU) |
| `analysis.yml` | figures and scripts in `Analysis/` (Windows) |
| `CellBender.yml`, `scAR.yml`, `CellClear.yml`, `base.yml` | separate environments of the first version of this study (tag `v1.0.1`) |
| `R_session_*.txt` | R packages of the first version (DecontX, SoupX, scCDC) |

```bash
conda env create -f benchmarking.yml
conda activate benchmarking
```

SoupX 1.6.2, decontX 1.8.0, scCDC 1.4 and Seurat 5.5.1 (all in R 4.5.2) are not part of the conda environment and have to be installed in R. The additional analyses in `Analysis/` used R 4.6.1 with decontX 1.10.0, SoupX 1.6.2 and edgeR 4.10.7. The GPU runs in `Analysis/gpu_test/` used PyTorch 2.9.1 with ROCm 7.2.1 on Windows.

The files were exported without build numbers and contain packages for the operating system on which they were created.
