"""SoupX on pooled and on separate libraries for WBC (cartridges) and PBMC (BD) (samples).

    benchmark    corrected matrix of the main analysis
    pooled       new run on all libraries together
    per batch    new run on every library separately

Both new runs use the same clusters (uncorrected data, Leiden resolution 1.0) and the profile from the sum
of all cells. Libraries on which SoupX fails because it finds no suitable markers are reported and left
out of all three comparisons. The PFC donors are handled in pfc_per_donor.py.

Usage:   python soupx_per_batch.py [wbc bd_pbmc]
Needs:   CellTypist, R with SoupX
Output:  figure_3_data/Supp_soupx_per_batch.csv, figure_3_data/Supp_soupx_per_batch_rho.csv
"""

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
import fig3_marker_enrichment as f3
from decontx_no_background import RSCRIPT, write
from soupx_complex import R_INT, annotate, directed_removal, matrix

BATCH = {'wbc': 'Cartridge', 'bd_pbmc': 'sample'}
OUT = Path('figure_3_data/Supp_soupx_per_batch.csv')
RHO = OUT.with_name('Supp_soupx_per_batch_rho.csv')


def soupx(X, cells, var, cl):
    """Run SoupX once. Returns the corrected matrix and rho, or (None, nan) if SoupX fails."""
    with tempfile.TemporaryDirectory(dir=f3.DATA) as tmp:
        d = Path(tmp)
        (d / 'run.R').write_text(R_INT, encoding='utf-8')
        (d / 'genes').write_text('\n'.join(var) + '\n')
        (d / 'clusters').write_text('\n'.join(cl) + '\n')
        write(X, cells, 'cells', d)
        np.asarray(X.sum(0, dtype=float)).ravel().astype('<f8').tofile(d / 'soup')
        if subprocess.run([RSCRIPT, str(d / 'run.R'), str(d)]).returncode:
            return None, np.nan
        C = sp.csr_matrix(
            (
                np.fromfile(d / 'out.x', '<i4').astype(np.float32),
                np.fromfile(d / 'out.i', '<i4'),
                np.fromfile(d / 'out.p', '<i4'),
            ),
            shape=X.shape,
        )
        return C, float((d / 'info').read_text().split()[0])


def run(ds):
    """Compare pooled and separate correction for one dataset."""
    with h5py.File(f3.h5(ds, 'soupx'), 'r') as h:
        cells, var = f3.df_index(h, 'obs'), f3.df_index(h, 'var')
    with h5py.File(f3.h5(ds, 'uncorrected'), 'r') as h:
        o = pd.DataFrame(
            {
                k: np.asarray(f3.read_elem(h[f'obs/{c}'])).astype(str)
                for k, c in [('cl', 'leiden_res1'), ('batch', BATCH[ds])]
            },
            index=f3.df_index(h, 'obs'),
        ).reindex(cells)
    assert o.notna().all().all(), 'cells without cluster or library'
    raw, cl, batch = matrix(ds, 'raw'), o.cl.to_numpy(), o.batch.to_numpy()
    parts, order, rho = [], [], []
    for b in [*pd.unique(batch), 'pooled']:
        t, i = time.time(), np.arange(len(cells)) if b == 'pooled' else np.flatnonzero(batch == b)
        C, r = soupx(raw[i], cells[i], var, cl[i])
        removed = np.nan if C is None else 100 * (1 - C.sum(dtype=float) / raw[i].sum(dtype=float))
        rho.append(dict(dataset=ds, batch=b, n_cells=len(i), rho=r, pct_removed=removed))
        print(
            f'  {b}: {len(i):,} cells, '
            + (
                'SoupX failed, library is left out'
                if C is None
                else f'rho {r:.3f}, {removed:.1f}% removed'
            )
            + f', {(time.time() - t) / 60:.1f} min',
            flush=True,
        )
        if b == 'pooled':
            pooled = C
        elif C is not None:
            parts.append(C)
            order.append(i)
    assert pooled is not None and parts, 'SoupX failed on the pooled data or on every library'
    # compare all runs on the cells of the libraries that could be corrected
    keep = np.concatenate(order)
    raw = raw[keep]
    unc = f3.uncorrected_labels(ds)[0].reindex(cells[keep]).to_numpy()
    lab, rows = {}, []
    for mode in ['benchmark', 'pooled', 'per batch']:
        C = (
            matrix(ds, 'corr')[keep]
            if mode == 'benchmark'
            else pooled[keep] if mode == 'pooled' else sp.vstack(parts, format='csr')
        )
        share, n = directed_removal(raw, C, var, ds, unc)
        lab[mode] = annotate(C, var, ds)
        rows.append(
            dict(
                dataset=ds,
                mode=mode,
                n_cells=len(keep),
                n_batches=len(parts),
                pct_removed=100 * (1 - C.sum(dtype=float) / raw.sum(dtype=float)),
                directed_removal=share,
                n_markers=n,
                label_changed_pct=100 * (lab[mode] != unc).mean(),
            )
        )
        del C
        gc.collect()
    for r in rows:
        r['label_disagreement_vs_pooled_pct'] = 100 * (lab[r['mode']] != lab['pooled']).mean()
    return pd.DataFrame(rows).round(3), pd.DataFrame(rho).round(3)


if __name__ == '__main__':
    for ds in sys.argv[1:] or list(BATCH):
        if OUT.exists() and ds in set(pd.read_csv(OUT).dataset):
            print(ds, 'already done')
            continue
        print(ds, flush=True)
        for new, f in zip(run(ds), (OUT, RHO)):
            if f == OUT:
                print(new.to_string(index=False), '\n', flush=True)
            (pd.concat([pd.read_csv(f), new]) if f.exists() else new).to_csv(f, index=False)
