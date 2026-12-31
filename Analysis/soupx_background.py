"""SoupX with two ambient profiles on the human-mouse mixtures.

    cells    profile from the sum of all cells, as in the main analysis (no raw matrix needed)
    empty    profile from droplets with fewer than 100 UMIs in the raw matrix, the SoupX default

Both runs use the same clusters. The run with "cells" serves as a control and should reproduce the SoupX
results in figure2_data/hgmm*_data.csv.

Usage:   python soupx_background.py [5k 6k ...] [--modes cells empty] [--data DIR] [--rscript PATH]
Needs:   R with SoupX
Output:  figure2_data/Supp_soupx_background.csv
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
from decontx_no_background import FILES, RSCRIPT, fetch, load_cells, metrics, read, write

R_CODE = r'''
suppressPackageStartupMessages({
  library(SoupX)
  library(Matrix)
})
options(warn = -1)
d <- commandArgs(TRUE)[1]
set.seed(1)
load_m <- function(n) {
  dims <- scan(file.path(d, paste0(n, ".dim")), quiet = TRUE)  # genes, cells, stored values
  rd <- function(e, what, k, s) readBin(file.path(d, paste0(n, e)), what, k, size = s, endian = "little")
  m <- new("dgCMatrix", x = as.numeric(rd(".x", "double", dims[3], 4)), i = rd(".i", "integer", dims[3], 4),
           p = rd(".p", "integer", dims[2] + 1, 4), Dim = as.integer(dims[1:2]))
  dimnames(m) <- list(readLines(file.path(d, "genes")), readLines(file.path(d, paste0(n, ".bc"))))
  m
}
toc <- load_m("cells")
n <- readBin(file.path(d, "soup"), "double", nrow(toc), endian = "little")  # counts per gene in the ambient profile
s <- setSoupProfile(SoupChannel(toc, toc, calcSoupProfile = FALSE),
                    data.frame(row.names = rownames(toc), est = n / sum(n), counts = n))
s <- setClusters(s, setNames(readLines(file.path(d, "clusters")), colnames(toc)))
s <- autoEstCont(s, doPlot = FALSE, verbose = FALSE)
out <- as(adjustCounts(s, roundToInt = TRUE, verbose = 0), "CsparseMatrix")
writeBin(as.numeric(out@x), file.path(d, "out.x"))
writeBin(out@i, file.path(d, "out.i"))
writeBin(out@p, file.path(d, "out.p"))
writeLines(c(format(s$metaData$rho[1]), as.character(packageVersion("SoupX"))), file.path(d, "info"))
'''


def clusters(a):
    """Leiden clusters with default settings on all genes, as in hgmm_soupx.ipynb."""
    b = a.copy()
    sc.pp.normalize_total(b)
    sc.pp.log1p(b)
    sc.pp.pca(b)
    sc.pp.neighbors(b)
    sc.tl.leiden(b)
    return b.obs['leiden'].astype(str).tolist()


def soup_profile(a, f_raw, data, mode):
    """Counts per gene in the ambient profile."""
    if mode == 'cells':
        return np.asarray(a.X.sum(0, dtype=float)).ravel()
    r = read(fetch(f_raw, data))
    assert (r.var_names == a.var_names).all()
    umi = np.asarray(r.X.sum(1)).ravel()
    # same range as estimateSoup in SoupX
    r = r[(umi > 0) & (umi < 100)]
    return np.asarray(r.X.sum(0, dtype=float)).ravel()


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('datasets', nargs='*', default=[])
    p.add_argument('--data', type=Path, default=Path('gpu_test/data'))
    p.add_argument('--rscript', default=RSCRIPT)
    p.add_argument('--modes', nargs='+', default=['cells', 'empty'], choices=['cells', 'empty'])
    args = p.parse_args()
    out = Path('figure2_data/Supp_soupx_background.csv')
    for k in args.datasets or [d for d in FILES if d != '1k']:
        f_cells, f_raw, mt_max, pct = FILES[k]
        a, species, human, mouse = load_cells(fetch(f_cells, args.data), mt_max, pct)
        cl = clusters(a)
        gc.collect()
        ref = (
            pd.read_csv(f'figure2_data/hgmm{k}_data.csv')
            .set_index('Tool')
            .loc['SoupX', 'pct removed true ambient']
        )
        for mode in args.modes:
            with tempfile.TemporaryDirectory() as tmp:
                d = Path(tmp)
                (d / 'run.R').write_text(R_CODE, encoding='utf-8')
                (d / 'genes').write_text('\n'.join(a.var_names) + '\n')
                (d / 'clusters').write_text('\n'.join(cl) + '\n')
                write(a.X, a.obs_names, 'cells', d)
                soup_profile(a, f_raw, args.data, mode).astype('<f8').tofile(d / 'soup')
                gc.collect()
                t = time.time()
                subprocess.run([args.rscript, str(d / 'run.R'), str(d)], check=True)
                t = (time.time() - t) / 60
                corr = sp.csr_matrix(
                    (
                        np.fromfile(d / 'out.x', '<f8'),
                        np.fromfile(d / 'out.i', '<i4'),
                        np.fromfile(d / 'out.p', '<i4'),
                    ),
                    shape=a.shape,
                )
                rho, version = (d / 'info').read_text().split()
            row = dict(
                dataset=f'hgmm{k}',
                mode=mode,
                n_clusters=len(set(cl)),
                rho=float(rho),
                **metrics(a.X, corr, species, human, mouse),
                runtime_min=t,
                sensitivity_benchmark=ref,
                soupx_version=version,
            )
            new = pd.DataFrame([row]).round(3)
            if out.exists():
                old = pd.read_csv(out)
                new = pd.concat(
                    [old[~((old.dataset == row['dataset']) & (old['mode'] == mode))], new]
                )
            new.to_csv(out, index=False)
            print(pd.DataFrame([row]).round(3).T.to_string(header=False), '\n', flush=True)
    d = pd.read_csv(out).drop(columns=['dataset', 'soupx_version'])
    print(
        'Mean and SD of all datasets in the output file:\n',
        d.groupby('mode').agg(['mean', 'std']).round(1).T.to_string(),
    )
