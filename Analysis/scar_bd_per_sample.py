"""scAR on PBMC (BD), corrected for all samples together (main analysis) or separately for each of the four.

Parameters are the same as in the main analysis (prob 0.995, sparsity 1, 200 epochs, batch size 64). The
ambient profile comes from the empty wells of the sample.

Usage:
    python scar_bd_per_sample.py scar    # scAR environment, GPU, finished samples are skipped
    python scar_bd_per_sample.py eval    # CellTypist
Output:  figure_3_data/Supp_scar_bd_per_sample.csv
"""

import gc
import os
import subprocess
import sys
import time
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
import fig3_marker_enrichment as f3

RAW = Path('gpu_test/data/bd_pbmc/BD_PBMC_raw.h5ad')
WORK = f3.DATA / 'pfc_batches' / 'scar_bd_pbmc'
OUT = Path('figure_3_data/Supp_scar_bd_per_sample.csv')


def layer(name):
    """A layer of the processed scAR file with cell names, gene names and samples."""
    with h5py.File(f3.h5('bd_pbmc', 'scar'), 'r') as h:
        return (
            f3.read_elem(h[f'layers/{name}']).tocsr().astype(np.float32),
            f3.df_index(h, 'obs'),
            f3.df_index(h, 'var'),
            np.asarray(f3.read_elem(h['obs/sample'])).astype(str),
        )


def scar_one(sample):
    """scAR for one sample. Runs in its own process."""
    import matplotlib

    matplotlib.use('Agg')
    import anndata as ad
    from scar import model, setup_anndata

    X, cells, var, s = layer('raw')
    X, cells = X[s == sample], cells[s == sample]
    with h5py.File(RAW, 'r') as h:
        # the samples are stored one after the other in the raw matrix
        i = np.flatnonzero(np.asarray(f3.read_elem(h['obs/sample'])).astype(str) == sample)
        a, b = i[0], i[-1] + 1
        assert len(i) == b - a
        ip = h['X/indptr'][a : b + 1].astype(np.int64)
        names = f3.df_index(h, 'obs')[a:b]
        assert f3.df_index(h, 'var').equals(var), 'genes are in a different order'
        R = sp.csr_matrix(
            (
                h['X/data'][ip[0] : ip[-1]].astype(np.float32),
                h['X/indices'][ip[0] : ip[-1]],
                ip - ip[0],
            ),
            shape=(b - a, len(var)),
        )
    assert cells.isin(names).all(), 'cells are missing in the raw matrix'
    keep = np.diff(R.indptr) > 0
    v = lambda: pd.DataFrame({'feature_types': 'Gene Expression'}, index=var)
    adata, raw = ad.AnnData(X, obs=pd.DataFrame(index=cells), var=v()), ad.AnnData(
        R[keep], obs=pd.DataFrame(index=names[keep]), var=v()
    )
    setup_anndata(adata=adata, raw_adata=raw, prob=0.995, kneeplot=False)
    del raw, R
    gc.collect()
    amb = adata.uns['ambient_profile_Gene Expression'].reindex(adata.var_names).fillna(0)
    m = model(
        raw_count=adata,
        ambient_profile=amb,
        feature_type='mRNA',
        sparsity=1,
        device=os.environ.get('SCAR_DEVICE', 'cuda'),
    )
    m.train(epochs=200, batch_size=64, verbose=False)
    m.inference()
    pd.Series(cells).to_csv(WORK / f'{sample}.txt', index=False, header=False)
    # final name last, so an interrupted run leaves no incomplete result
    sp.save_npz(WORK / f'tmp_{sample}.npz', sp.csr_matrix(m.native_counts).astype(np.float32))
    (WORK / f'tmp_{sample}.npz').replace(WORK / f'{sample}.npz')


def run_scar():
    """scAR for every sample, starting with the smallest."""
    if os.name == 'nt':
        import ctypes

        # keep Windows from going to sleep during the run
        ctypes.windll.kernel32.SetThreadExecutionState(0x80000000 | 0x00000001)
    with h5py.File(f3.h5('bd_pbmc', 'scar'), 'r') as h:
        n = pd.Series(np.asarray(f3.read_elem(h['obs/sample'])).astype(str)).value_counts()
    for k, s in enumerate(n.index[::-1], 1):
        if (WORK / f'{s}.npz').exists():
            print(s, 'already done')
            continue
        t = time.time()
        print(f'[{k}/4] {s}: {n[s]:,} cells, started {time.strftime("%Y-%m-%d %H:%M")}', flush=True)
        subprocess.run([sys.executable, __file__, 'scar_one', s], check=True)
        print(f'      done after {(time.time() - t) / 60:.0f} min', flush=True)


def evaluate():
    """Compare pooled and separate correction: changed labels, removed and added counts, directed marker removal."""
    from soupx_complex import annotate, directed_removal

    f = sorted(p for p in WORK.glob('*.npz') if not p.stem.startswith('tmp_'))
    print(f'{len(f)} of 4 samples available')
    names = pd.Index(np.concatenate([np.loadtxt(p.with_suffix('.txt'), dtype=str) for p in f]))
    raw, cells, var, s = layer('raw')
    i = cells.get_indexer(names)
    assert (i >= 0).all()
    raw, s = raw[i], s[i]
    unc = f3.uncorrected_labels('bd_pbmc')[0].reindex(names).to_numpy()
    lab, rows = {}, []
    for mode in ['pooled', 'per sample']:
        C = (
            layer('corr')[0][i]
            if mode == 'pooled'
            else sp.vstack([sp.load_npz(p) for p in f], format='csr')
        )
        # rounded like the matrices of the main analysis
        C.data = np.rint(C.data)
        C.eliminate_zeros()
        d = (C - raw).tocsr().data
        tot = raw.sum(dtype=float)
        share, n = directed_removal(raw, C, var, 'bd_pbmc', unc)
        lab[mode] = annotate(C, var, 'bd_pbmc')
        del C
        gc.collect()
        for g in ['all', *pd.unique(s)]:
            m = np.ones(len(s), bool) if g == 'all' else s == g
            rows.append(
                dict(
                    mode=mode,
                    sample=g,
                    n_cells=int(m.sum()),
                    label_changed_pct=100 * (lab[mode][m] != unc[m]).mean(),
                    **(
                        dict(
                            pct_removed=-100 * d[d < 0].sum(dtype=float) / tot,
                            pct_added=100 * d[d > 0].sum(dtype=float) / tot,
                            directed_removal=share,
                            n_markers=n,
                        )
                        if g == 'all'
                        else {}
                    ),
                )
            )
    print(pd.DataFrame(rows).round(2).to_string(index=False))
    print(
        f'Labels that differ between pooled and separate correction: {100 * (lab["pooled"] != lab["per sample"]).mean():.2f}%'
    )
    pd.DataFrame(rows).round(3).to_csv(OUT, index=False)


if __name__ == '__main__':
    WORK.mkdir(parents=True, exist_ok=True)
    step = sys.argv[1] if len(sys.argv) > 1 else ''
    if step == 'scar_one':
        scar_one(sys.argv[2])
    elif step in ('scar', 'eval'):
        {'scar': run_scar, 'eval': evaluate}[step]()
    else:
        sys.exit(__doc__)
