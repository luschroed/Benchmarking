"""Which ambient profile did SoupX use in the main analysis?

SoupX removes counts in proportion to the ambient profile. The distribution of the removed counts over the
genes is therefore compared with the sum of all cells and with the empty droplets. A distance of 0
means that both distributions are identical. The files are read in blocks to save memory.

Usage:   python soupx_profile_test.py [hgmm6k pbmc bd_pbmc wbc pfc]
Output:  printed only
"""

import os
import sys
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
from anndata.utils import make_index_unique

PROC, RAW = Path(os.environ.get('BENCH_DATA', 'data')), Path('gpu_test/data')
# dataset: (file prefix, raw matrix)
DS = {
    'hgmm6k': ('hgmm6k', '5k_hgmm_v3_nextgem_raw_feature_bc_matrix.h5'),
    'pbmc': (
        'PBMC',
        '60k_Human_TotalSeqB_hashing_3p_gem-x_Multiplex_count_raw_feature_bc_matrix.h5',
    ),
    'bd_pbmc': ('BD_PBMC', 'BD_PBMC_raw.h5ad'),
    'wbc': ('WBC', 'WBC_raw.h5ad'),
    'pfc': ('PFC', 'PFC_raw.h5ad'),
}
BLOCK = 50_000_000


def names(g):
    """Unique gene names of an .h5ad file."""
    return make_index_unique(pd.Index(g[g.attrs['_index']].asstr()[:]))


def gene_sums(m, n_genes, rows=None):
    """Sum per gene. rows selects cells or droplets and needs a matrix stored by row."""
    out = np.zeros(n_genes)
    ptr = m['indptr'][:]
    nnz = int(ptr[-1])
    by_gene = m.attrs.get('encoding-type', 'csr_matrix') == 'csc_matrix'
    for a in range(0, nnz, BLOCK):
        b = min(a + BLOCK, nnz)
        x = m['data'][a:b].astype(float)
        # row (CSR) or gene (CSC) of every stored value
        major = np.searchsorted(ptr, np.arange(a, b), side='right') - 1
        gene = major if by_gene else m['indices'][a:b]
        if rows is not None:
            x = x * rows[major]
        out += np.bincount(gene, weights=x, minlength=n_genes)
    return out


def umis(m, keep):
    """UMIs per droplet, counting only the genes in keep."""
    ptr = m['indptr'][:]
    n = len(ptr) - 1
    out = np.zeros(n)
    nnz = int(ptr[-1])
    for a in range(0, nnz, BLOCK):
        b = min(a + BLOCK, nnz)
        major = np.searchsorted(ptr, np.arange(a, b), side='right') - 1
        out += np.bincount(
            major, weights=m['data'][a:b].astype(float) * keep[m['indices'][a:b]], minlength=n
        )
    return out


def empty_profile(path):
    """Sum per gene over droplets with 1 to 99 UMIs, and the number of these droplets."""
    with h5py.File(path, 'r') as h:
        # 10x files are stored by barcode
        if path.suffix == '.h5':
            m = h['matrix']
            ids = m['features/name'].asstr()[:]
            keep = m['features/feature_type'].asstr()[:] == 'Gene Expression'
        else:
            m = h['X']
            ids = h['var'][h['var'].attrs['_index']].asstr()[:]
            keep = np.ones(len(ids), bool)
            assert m.attrs['encoding-type'] == 'csr_matrix', 'raw matrix is not stored by row'
        u = umis(m, keep)
        # same range as estimateSoup in SoupX
        rows = (u > 0) & (u < 100)
        s = gene_sums(m, len(ids), rows)[keep] if rows.any() else np.zeros(keep.sum())
    return pd.Series(s, make_index_unique(pd.Index(ids[keep]))), int(rows.sum())


if __name__ == '__main__':
    for k in sys.argv[1:] or DS:
        name, raw_file = DS[k]
        with h5py.File(PROC / k / f'{name}_soupx_processed.h5ad', 'r') as h:
            var = names(h['var'])
            raw = gene_sums(h['layers/raw'], len(var))
            removed = raw - gene_sums(h['layers/corr'], len(var))
        empty, n = empty_profile(RAW / k / raw_file)
        print(
            f'\n{k}: {100 * removed.sum() / raw.sum():.2f}% removed, {n:,} droplets with < 100 UMIs, genes found: {var.isin(empty.index).mean():.1%}',
            flush=True,
        )
        dist = {}
        for label, p in [
            ('cells', raw),
            ('empty droplets', empty.reindex(var).fillna(0).to_numpy()),
        ]:
            if p.sum() == 0:
                print(f'  {label}: no profile available')
                continue
            dist[label] = 0.5 * np.abs(removed / removed.sum() - p / p.sum()).sum()
            print(f'  distance to the profile from {label}: {dist[label]:.3f}')
        print('  -> used:', min(dist, key=dist.get))
