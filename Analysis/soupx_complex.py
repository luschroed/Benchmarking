"""SoupX with two ambient profiles on the blood and brain datasets.

    benchmark    corrected matrix of the main analysis
    cells        new run with the profile from the sum of all cells
    empty        new run with the profile from empty droplets (fewer than 100 UMIs)

The two new runs use the same clusters (uncorrected data, Leiden resolution 1.0). They differ only in the
profile, whereas benchmark and cells differ only in the clusters. WBC is missing because its raw matrix
has no barcodes with fewer than 100 UMIs.

Usage:   python soupx_complex.py [pbmc bd_pbmc pfc] [--rscript PATH] [--tmp DIR]
Needs:   CellTypist, R with SoupX
Output:  figure_3_data/Supp_soupx_profile_complex.csv (finished datasets are skipped)
"""

import argparse
import gc
import subprocess
import sys
import tempfile
import time
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, 'gpu_test')
import compare_wbc_scar as ct
import fig3_marker_enrichment as f3
from decontx_no_background import RSCRIPT, write
from soupx_background import R_CODE
from soupx_profile_test import DS as RAWFILE, RAW, empty_profile

OUT = Path('figure_3_data/Supp_soupx_profile_complex.csv')
MODEL = {'pfc': 'Adult_Human_PrefrontalCortex.pkl'}
# corrected counts as 32-bit integers to save space
R_INT = R_CODE.replace('writeBin(as.numeric(out@x)', 'writeBin(as.integer(out@x)')


def matrix(ds, layer):
    """Raw or corrected counts from the SoupX file of a dataset."""
    with h5py.File(f3.h5(ds, 'soupx'), 'r') as h:
        return f3.read_elem(h[f'layers/{layer}']).tocsr().astype(np.float32)


def annotate(X, var, ds, step=50_000):
    """Major cell types from CellTypist, computed in blocks because every cell is annotated on its own."""
    ct.MODEL = MODEL.get(ds, 'Immune_All_High.pkl')
    lab = [
        ct.annotate(X[a : a + step], var, [str(i) for i in range(a, min(a + step, X.shape[0]))])
        for a in range(0, X.shape[0], step)
    ]
    return f3.to_coarse(ds, np.concatenate(lab))


def directed_removal(raw, corr, var, ds, labels):
    """Directed marker removal as in Figure 3, and the number of markers used.

    For every marker, the loss outside its cell type is divided by the total change (loss outside plus change
    inside). The result is the median per cell type, then across cell types.
    """
    n = pd.Series(labels).value_counts()
    mk, _ = f3.marker_table(f3.DATASETS[ds][1], var, set(n.index[n >= 50]))
    genes = sorted(set(mk.gene))
    idx = var.get_indexer(genes)
    col = {g: i for i, g in enumerate(genes)}
    R, C = raw[:, idx].tocsc(), corr[:, idx].tocsc()
    rows = []
    for grp, gene in mk.itertuples(index=False):
        inn = np.isin(labels, grp.split('|'))
        r, c = (M[:, col[gene]].toarray().ravel() for M in (R, C))
        # skip markers that are rare in their own cell type or absent elsewhere
        if (r[inn] > 0).mean() < 0.1 or r[~inn].sum() < 50:
            continue
        out = max(100 * (1 - c[~inn].sum() / r[~inn].sum()), 0)
        chg = 100 * abs(c[inn].sum() / r[inn].sum() - 1)
        # ignore markers that hardly changed
        if out + chg >= 1:
            rows.append((grp, 100 * out / (out + chg)))
    s = pd.DataFrame(rows, columns=['group', 'share'])
    return s.groupby('group').share.median().median(), len(s)


def run_soupx(ds, var, cells, args, d):
    """Run SoupX with both profiles and return the estimated contamination (rho).

    The corrected matrices are left in the folder d as res_cells.* and res_empty.*.
    """
    raw = matrix(ds, 'raw')
    profile = {'cells': np.asarray(raw.sum(0, dtype=float)).ravel()}
    write(raw, cells, 'cells', d)
    del raw
    gc.collect()
    with h5py.File(f3.h5(ds, 'uncorrected'), 'r') as h:
        cl = pd.Series(
            np.asarray(f3.read_elem(h['obs/leiden_res1']), dtype=str), index=f3.df_index(h, 'obs')
        ).reindex(cells)
    assert cl.notna().all(), 'cells without a cluster'
    (d / 'clusters').write_text('\n'.join(cl) + '\n')
    (d / 'genes').write_text('\n'.join(var) + '\n')
    (d / 'run.R').write_text(R_INT, encoding='utf-8')
    emp, n = empty_profile(RAW / ds / RAWFILE[ds][1])
    profile['empty'] = emp.reindex(var).fillna(0).to_numpy()
    print(f'  {cl.nunique()} clusters, {n:,} empty droplets', flush=True)
    rho = {}
    for mode, p in profile.items():
        t = time.time()
        p.astype('<f8').tofile(d / 'soup')
        subprocess.run([args.rscript, str(d / 'run.R'), str(d)], check=True)
        for e in 'xip':
            (d / f'out.{e}').replace(d / f'res_{mode}.{e}')
        rho[mode] = float((d / 'info').read_text().split()[0])
        print(f'  SoupX {mode}: rho {rho[mode]:.3f}, {(time.time() - t) / 60:.1f} min', flush=True)
    return rho


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('datasets', nargs='*', default=[])
    ap.add_argument('--rscript', default=RSCRIPT)
    ap.add_argument('--tmp', default=None)
    args = ap.parse_args()
    done = pd.read_csv(OUT) if OUT.exists() else pd.DataFrame(columns=['dataset'])
    for ds in args.datasets or ['pbmc', 'bd_pbmc', 'pfc']:
        if ds in set(done.dataset):
            print(ds, 'already done')
            continue
        print(ds, flush=True)
        with h5py.File(f3.h5(ds, 'soupx'), 'r') as h:
            cells, var = f3.df_index(h, 'obs'), f3.df_index(h, 'var')
        unc = f3.uncorrected_labels(ds)[0].reindex(cells).to_numpy()
        with tempfile.TemporaryDirectory(dir=args.tmp) as tmp:
            d = Path(tmp)
            rho = run_soupx(ds, var, cells, args, d)
            raw = matrix(ds, 'raw')
            lab, rows = {}, []
            for v in ['benchmark', 'cells', 'empty']:
                corr = (
                    matrix(ds, 'corr')
                    if v == 'benchmark'
                    else sp.csr_matrix(
                        (
                            np.fromfile(d / f'res_{v}.x', '<i4').astype(np.float32),
                            np.fromfile(d / f'res_{v}.i', '<i4'),
                            np.fromfile(d / f'res_{v}.p', '<i4'),
                        ),
                        shape=raw.shape,
                    )
                )
                share, n = directed_removal(raw, corr, var, ds, unc)
                lab[v] = annotate(corr, var, ds)
                rows.append(
                    dict(
                        dataset=ds,
                        variant=v,
                        rho=rho.get(v),
                        pct_removed=100 * (1 - corr.sum(dtype=float) / raw.sum(dtype=float)),
                        directed_removal=share,
                        n_markers=n,
                        label_changed_pct=100 * (lab[v] != unc).mean(),
                    )
                )
                print(
                    '  '
                    + ', '.join(
                        f'{k} {x:.3f}' if isinstance(x, float) else f'{k} {x}'
                        for k, x in rows[-1].items()
                        if k != 'dataset'
                    ),
                    flush=True,
                )
                del corr
                gc.collect()
            for r in rows:
                r['label_disagreement_vs_cells_pct'] = (
                    100 * (lab[r['variant']] != lab['cells']).mean()
                )
            del raw
            gc.collect()
        done = pd.concat([done, pd.DataFrame(rows).round(3)], ignore_index=True)
        done.to_csv(OUT, index=False)
    print('\n' + done.to_string(index=False))
