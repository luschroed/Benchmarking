"""Repeated runs of scAR on WBC.

Compares the run of the main analysis (CPU) with the runs of run_all_scar.py: same settings on a GPU, a
repetition and the batch mode. All matrices are annotated in the same way (CellTypist Immune_All_High per
cell, without majority voting).

Usage:   python compare_wbc_scar.py      (in gpu_test/, CellTypist needed)
Output in wbc_eval/:
    runs.csv                        removed and added counts, changed labels per run
    pairwise.csv                    correlation and differing labels between two runs
    markers_121.csv                 marker genes in the 121 cells of Figure 4C
    granulocytes_by_cartridge.csv   cells labeled as granulocytes per cartridge
"""

import os
from pathlib import Path
import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

try:
    from anndata.io import read_elem
except ImportError:
    from anndata.experimental import read_elem

HERE = Path(__file__).resolve().parent
PROJ = HERE.parent
DATA = Path(os.environ.get('WBC_DATA', os.path.join(os.environ.get('BENCH_DATA', 'data'), 'wbc')))
OUT = HERE / 'wbc_eval'
MARKERS = ['CD3E', 'CD3D', 'IL7R', 'S100A8', 'S100A9', 'CSF3R', 'LTF', 'LCN2', 'CCL2', 'IFNG']
MODEL = 'Immune_All_High.pkl'
# cells used for the correlation of single values
N_SAMPLE = 1000


def layer(path, name):
    """A layer (or X) of a file with its obs and var tables."""
    with h5py.File(path, 'r') as h:
        X = read_elem(h[f'layers/{name}'] if name else h['X']).tocsr().astype(np.float32)
        obs, var = read_elem(h['obs']), read_elem(h['var'])
    return X, obs, var


def annotate(X, var_names, obs_names):
    """Major cell type of every cell from CellTypist."""
    import celltypist

    a = ad.AnnData(X=X.copy(), obs=pd.DataFrame(index=obs_names), var=pd.DataFrame(index=var_names))
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    return (
        celltypist.annotate(a, model=MODEL, majority_voting=False)
        .predicted_labels['predicted_labels']
        .astype(str)
        .values
    )


def main():
    """Annotate all runs and compare them."""
    OUT.mkdir(exist_ok=True)
    raw, obs, var = layer(DATA / 'WBC_scar_processed.h5ad', 'raw')
    cells, genes = obs.index.astype(str), var.index.astype(str)
    cart = obs['Cartridge'].astype(str).values
    g121 = pd.read_csv(
        PROJ / 'figure4_data' / 'Fig4c_wbc_granulocytes_counts.csv', header=[0, 1], index_col=0
    ).index
    i121 = cells.get_indexer(g121.astype(str))
    assert (i121 >= 0).all(), 'the 121 cells were not found'
    sample = np.random.default_rng(0).choice(len(cells), N_SAMPLE, replace=False)
    vm = genes.get_indexer(MARKERS)

    runs = {'raw': lambda: raw, 'CPU': lambda: layer(DATA / 'WBC_scar_processed.h5ad', 'corr')[0]}
    for key, lab in [('wbc', 'GPU'), ('wbc_batch', 'GPU batch'), ('wbc_rep2', 'GPU rep2')]:
        f = HERE / 'scar_out' / f'{key}_scar_gpu.h5ad'
        if f.exists():
            runs[lab] = lambda f=f: _gpu(f, cells, genes)

    res, store = [], {}
    for lab, load in runs.items():
        print(f'{lab}: loading and annotating ...', flush=True)
        X = load()
        labels = annotate(X, genes, cells)
        diff = (X - raw).tocsr() if lab != 'raw' else None
        store[lab] = {
            'labels': labels,
            'cell_tot': np.asarray(X.sum(1)).ravel(),
            'gene_tot': np.asarray(X.sum(0)).ravel(),
            'sample': np.log1p(X[sample].toarray()).ravel(),
            'det121': 100 * (X[i121][:, vm].toarray() > 0).mean(0),
        }
        r = {'run': lab, 'net_removed_pct': 100 * (1 - X.sum() / raw.sum())}
        if diff is not None:
            r['added_pct_of_raw'] = 100 * diff.data[diff.data > 0].sum() / raw.sum()
            r['removed_pct_of_raw'] = -100 * diff.data[diff.data < 0].sum() / raw.sum()
        r['n_granulocytes'] = int((labels == 'Granulocytes').sum())
        r['n121_granulocytes'] = int((labels[i121] == 'Granulocytes').sum())
        res.append(r)
        del X, diff

    raw_lab = store['raw']['labels']
    unc = read_elem(h5py.File(DATA / 'WBC_uncorrected_processed.h5ad', 'r')['obs'])
    unc_lab = unc['celltypist_predicted_label_coarse'].astype(str).reindex(cells).values
    # The raw counts should get the same labels as in the main analysis.
    ok = unc_lab != 'nan'
    print(
        f'Check: labels of the raw counts match the stored labels for {100 * (raw_lab[ok] == unc_lab[ok]).mean():.2f}% of the cells'
    )
    for r in res:
        r['label_changed_vs_raw_pct'] = 100 * (store[r['run']]['labels'] != raw_lab).mean()
    runs_df = pd.DataFrame(res).round(3)
    runs_df.to_csv(OUT / 'runs.csv', index=False)

    pw = []
    labs = [l for l in store if l != 'raw']
    for i, a in enumerate(labs):
        for b in labs[i + 1 :]:
            A, B = store[a], store[b]
            pw.append(
                {
                    'a': a,
                    'b': b,
                    'r_cell_totals': np.corrcoef(A['cell_tot'], B['cell_tot'])[0, 1],
                    'r_gene_totals': np.corrcoef(A['gene_tot'], B['gene_tot'])[0, 1],
                    'r_log1p_values_1000cells': np.corrcoef(A['sample'], B['sample'])[0, 1],
                    'label_disagreement_pct': 100 * (A['labels'] != B['labels']).mean(),
                    'n121_both_granulocytes': int(
                        (
                            (A['labels'][i121] == 'Granulocytes')
                            & (B['labels'][i121] == 'Granulocytes')
                        ).sum()
                    ),
                }
            )
    pw_df = pd.DataFrame(pw).round(4)
    pw_df.to_csv(OUT / 'pairwise.csv', index=False)

    m121 = pd.DataFrame({l: s['det121'] for l, s in store.items()}, index=MARKERS).round(0)
    m121.to_csv(OUT / 'markers_121.csv')
    gc = pd.DataFrame(
        {l: pd.Series(cart[s['labels'] == 'Granulocytes']).value_counts() for l, s in store.items()}
    )
    gc.insert(0, 'cells', pd.Series(cart).value_counts())
    gc = gc.fillna(0).astype(int)
    gc.to_csv(OUT / 'granulocytes_by_cartridge.csv')

    pd.set_option('display.width', 200)
    print(
        '\nRuns\n',
        runs_df.to_string(index=False),
        '\n\nPairwise\n',
        pw_df.to_string(index=False),
        '\n\nDetection in the 121 cells (%)\n',
        m121.to_string(),
        '\n\nGranulocytes per cartridge\n',
        gc.to_string(),
    )


def _gpu(f, cells, genes):
    """Corrected counts of a GPU run, with a check that cells and genes match."""
    a = ad.read_h5ad(f)
    assert (a.obs_names.astype(str) == cells).all() and (
        a.var_names.astype(str) == genes
    ).all(), f'{f}: cells or genes differ'
    return sp.csr_matrix(a.X, dtype=np.float32)


if __name__ == '__main__':
    main()
