"""DecontX with and without the raw count matrix on the human-mouse mixtures.

Filtering, species assignment and metrics are the same as in the main analysis. The run with the raw matrix
("full") serves as a control and should reproduce the DecontX results in figure2_data/hgmm*_data.csv.

Usage:   python decontx_no_background.py [5k 6k ...] [--modes nobg full] [--data DIR] [--rscript PATH]
Needs:   R with decontX. 10x files that are missing in --data are downloaded.
Output:  figure2_data/Supp_decontx_background.csv

fetch, load_cells, write and metrics are also used by other scripts.
"""

import argparse
import gc
import subprocess
import tempfile
import time
from pathlib import Path
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import median_abs_deviation

URL = 'https://cf.10xgenomics.com/samples/cell-exp/'
# dataset: (filtered matrix, raw matrix, maximum % mitochondrial counts, percentile of ambiguous cells)
FILES = {
    '1k': (
        '4.0.0/SC3_v3_NextGem_DI_Human_Mouse_1K/SC3_v3_NextGem_DI_Human_Mouse_1K_filtered_feature_bc_matrix.h5',
        '4.0.0/SC3_v3_NextGem_DI_Human_Mouse_1K/SC3_v3_NextGem_DI_Human_Mouse_1K_raw_feature_bc_matrix.h5',
        8,
        1,
    ),
    '5k': (
        '3.0.0/hgmm_5k_v3/hgmm_5k_v3_filtered_feature_bc_matrix.h5',
        '3.0.0/hgmm_5k_v3/hgmm_5k_v3_raw_feature_bc_matrix.h5',
        20,
        5,
    ),
    '6k': (
        '3.0.2/5k_hgmm_v3_nextgem/5k_hgmm_v3_nextgem_filtered_feature_bc_matrix.h5',
        '3.0.2/5k_hgmm_v3_nextgem/5k_hgmm_v3_nextgem_raw_feature_bc_matrix.h5',
        20,
        5,
    ),
    '10k': (
        '8.0.0/10k_hgmm_3p_gemx_10k_hgmm_3p_gemx/10k_hgmm_3p_gemx_10k_hgmm_3p_gemx_count_sample_filtered_feature_bc_matrix.h5',
        '8.0.0/10k_hgmm_3p_gemx_Multiplex/10k_hgmm_3p_gemx_Multiplex_count_raw_feature_bc_matrix.h5',
        8,
        5,
    ),
    '12k': (
        '3.0.2/10k_hgmm_v3_nextgem/10k_hgmm_v3_nextgem_filtered_feature_bc_matrix.h5',
        '3.0.2/10k_hgmm_v3_nextgem/10k_hgmm_v3_nextgem_raw_feature_bc_matrix.h5',
        20,
        5,
    ),
    '20k': (
        '6.1.0/20k_hgmm_3p_HT_nextgem_Chromium_X/20k_hgmm_3p_HT_nextgem_Chromium_X_filtered_feature_bc_matrix.h5',
        '6.1.0/20k_hgmm_3p_HT_nextgem_Chromium_X/20k_hgmm_3p_HT_nextgem_Chromium_X_raw_feature_bc_matrix.h5',
        20,
        5,
    ),
}

R_CODE = r'''
suppressPackageStartupMessages({
  library(decontX)
  library(Matrix)
  library(SingleCellExperiment)
})
d <- commandArgs(TRUE)[1]
bg <- commandArgs(TRUE)[2] == "full"
load_sce <- function(n) {
  dims <- scan(file.path(d, paste0(n, ".dim")), quiet = TRUE)  # genes, cells, stored values
  rd <- function(e, what, k, s) readBin(file.path(d, paste0(n, e)), what, k, size = s, endian = "little")
  m <- new("dgCMatrix", x = as.numeric(rd(".x", "double", dims[3], 4)), i = rd(".i", "integer", dims[3], 4),
           p = rd(".p", "integer", dims[2] + 1, 4), Dim = as.integer(dims[1:2]))
  SingleCellExperiment(assays = list(counts = m), colData = DataFrame(row.names = readLines(file.path(d, paste0(n, ".bc")))),
                       rowData = DataFrame(row.names = readLines(file.path(d, "genes"))))
}
sce <- load_sce("cells")
sce <- if (bg) decontX(sce, background = load_sce("raw"), verbose = FALSE) else decontX(sce, verbose = FALSE)
out <- as(assay(sce, "decontXcounts"), "CsparseMatrix")
writeBin(out@x, file.path(d, "out.x"))
writeBin(out@i, file.path(d, "out.i"))
writeBin(out@p, file.path(d, "out.p"))
cat("decontX", as.character(packageVersion("decontX")), "\n")
'''

# newest R installation on Windows, otherwise Rscript from the PATH
WIN = sorted(Path(r'C:\Program Files\R').glob('R-*/bin/Rscript.exe'))
RSCRIPT = str(WIN[-1]) if WIN else 'Rscript'


def fetch(rel, data):
    """Path of a 10x file, downloaded if it is not in the data folder."""
    f = data / Path(rel).name
    hit = [f] if f.exists() else list(data.rglob(f.name))
    if hit:
        return hit[0]
    print('downloading', f.name, flush=True)
    tmp = f.with_suffix('.part')
    subprocess.run(['curl', '-fL', '-sS', '-o', str(tmp), URL + rel], check=True)
    tmp.rename(f)
    return f


def read(f):
    """Read a 10x .h5 file with unique gene names."""
    a = sc.read_10x_h5(f)
    a.var_names_make_unique()
    return a


def load_cells(f, mt_max, pct):
    """Filter the cells and assign them to human or mouse.

    Cells are removed if they exceed the mitochondrial limit or deviate by more than 5 median absolute
    deviations. The cells with the least clear species assignment (percentile pct) are called ambiguous.
    """
    a = read(f)
    human, mouse = (
        a.var_names.str.startswith(p) for p in (('hg19_', 'GRCh38_'), ('mm10_', 'GRCm39_'))
    )
    a.var['mt'] = a.var_names.str.contains(r'^[^_]+_+(?:MT|mt)-')
    sc.pp.calculate_qc_metrics(a, qc_vars=['mt'], percent_top=[20], log1p=True, inplace=True)
    keep = np.array(a.obs.pct_counts_mt <= mt_max)
    for m in ['log1p_total_counts', 'log1p_n_genes_by_counts', 'pct_counts_in_top_20_genes']:
        v = a.obs[m].to_numpy()
        keep &= np.abs(v - np.median(v)) <= 5 * median_abs_deviation(v)
    a = a[keep].copy()
    h, m = (np.asarray(a.X[:, g].sum(1), dtype=float).ravel() for g in (human, mouse))
    major = np.maximum(h, m) / (h + m)
    species = np.where(
        major > np.percentile(major, pct), np.where(h > m, 'human', 'mouse'), 'ambiguous'
    )
    return a, species, human, mouse


def write(X, bc, name, d):
    """Write a matrix as binary files for R.

    A cells x genes matrix in CSR format has the same arrays as a genes x cells matrix in CSC format, so it
    does not have to be transposed.
    """
    X = X.tocsr()
    X.sort_indices()
    X.data.astype('<f4').tofile(d / f'{name}.x')
    X.indices.astype('<i4').tofile(d / f'{name}.i')
    X.indptr.astype('<i4').tofile(d / f'{name}.p')
    (d / f'{name}.dim').write_text(f'{X.shape[1]} {X.shape[0]} {X.nnz}')
    (d / f'{name}.bc').write_text('\n'.join(bc) + '\n')


def metrics(raw, corr, species, human, mouse):
    """Sensitivity, precision and related metrics of a corrected matrix.

    Counts of the other species are known to be ambient. Ambient counts of the own species cannot be observed
    and are estimated from the cross-species counts (exp_h and exp_m).
    """
    H, M = species == 'human', species == 'mouse'
    s = lambda X, cells, genes: float(X[cells][:, genes].sum(dtype=np.float64))
    # (raw, corrected) counts: human in human, mouse in mouse, mouse in human, human in mouse
    hh, mm, mh, hm = (
        (s(raw, c, g), s(corr, c, g)) for c, g in [(H, human), (M, mouse), (H, mouse), (M, human)]
    )
    exp_h = hm[0] / (mm[0] + hm[0]) * (hh[0] + mh[0])
    exp_m = mh[0] / (hh[0] + mh[0]) * (mm[0] + hm[0])
    rem_h, rem_m = hh[0] - hh[1], mm[0] - mm[1]
    amb = mh[0] + hm[0]
    known = amb - mh[1] - hm[1]
    total = amb + hh[0] + mm[0]
    removed = known + rem_h + rem_m
    fp = max(rem_h - exp_h, 0) + max(rem_m - exp_m, 0)
    tn = total - amb - exp_h - exp_m - fp
    return dict(
        n_cells=int((H | M).sum()),
        sensitivity=100 * known / amb,
        precision=min(100 * (known + min(rem_h, exp_h) + min(rem_m, exp_m)) / removed, 100),
        specificity=100 * tn / (tn + fp),
        pct_removed=100 * removed / total,
        # removed counts relative to the expected ambient counts of the own species
        ratio_human=rem_h / exp_h,
        ratio_mouse=rem_m / exp_m,
        pct_expected_ambient_removed=100
        * (known + min(rem_h, exp_h) + min(rem_m, exp_m))
        / (amb + exp_h + exp_m),
        fold_deviation=2 ** ((abs(np.log2(rem_h / exp_h)) + abs(np.log2(rem_m / exp_m))) / 2),
    )


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('datasets', nargs='*', default=[])
    p.add_argument('--data', type=Path, default=Path('gpu_test/data'))
    p.add_argument('--rscript', default=RSCRIPT)
    p.add_argument('--modes', nargs='+', default=['nobg', 'full'], choices=['nobg', 'full'])
    args = p.parse_args()
    out = Path('figure2_data/Supp_decontx_background.csv')
    # hgmm1k is not part of the reported means
    for k in args.datasets or [d for d in FILES if d != '1k']:
        f_cells, f_raw, mt_max, pct = FILES[k]
        a, species, human, mouse = load_cells(fetch(f_cells, args.data), mt_max, pct)
        ref = (
            pd.read_csv(f'figure2_data/hgmm{k}_data.csv')
            .set_index('Tool')
            .loc['DecontX', 'pct removed true ambient']
        )
        for mode in args.modes:
            with tempfile.TemporaryDirectory() as tmp:
                d = Path(tmp)
                (d / 'run.R').write_text(R_CODE, encoding='utf-8')
                (d / 'genes').write_text('\n'.join(a.var_names) + '\n')
                write(a.X, a.obs_names, 'cells', d)
                if mode == 'full':
                    r = read(fetch(f_raw, args.data))
                    assert (r.var_names == a.var_names).all()
                    write(r.X, r.obs_names, 'raw', d)
                    del r
                    gc.collect()
                t = time.time()
                subprocess.run([args.rscript, str(d / 'run.R'), str(d), mode], check=True)
                t = (time.time() - t) / 60
                corr = sp.csr_matrix(
                    (
                        np.fromfile(d / 'out.x', '<f8'),
                        np.fromfile(d / 'out.i', '<i4'),
                        np.fromfile(d / 'out.p', '<i4'),
                    ),
                    shape=a.shape,
                )
            row = dict(
                dataset=f'hgmm{k}',
                mode=mode,
                **metrics(a.X, corr, species, human, mouse),
                runtime_min=t,
                sensitivity_benchmark=ref,
            )
            new = pd.DataFrame([row]).round(3)
            if out.exists():
                old = pd.read_csv(out)
                new = pd.concat(
                    [old[~((old.dataset == row['dataset']) & (old['mode'] == mode))], new]
                )
            new.to_csv(out, index=False)
            print(pd.DataFrame([row]).round(2).T.to_string(header=False), flush=True)
    d = pd.read_csv(out).drop(columns='dataset')
    print(
        '\nMean and SD of all datasets in the output file:\n',
        d.groupby('mode').agg(['mean', 'std']).round(1).T.to_string(),
    )
