"""Agreement of unsupervised clusters before and after correction.

Part 1 compares the Leiden clusters of the uncorrected and the corrected data on shared cells, using the
adjusted Rand index (ARI) and normalized mutual information (NMI).
Part 2 repeats the clustering of the uncorrected data with other random seeds. This shows how much the
clusters differ without any correction. Seed 0 checks that the stored clusters are reproduced.

Usage:   python supp_ari_leiden.py [BENCH_DATA]
Output:  figure_3_data/Supp_ARI_leiden.csv, figure_3_data/Supp_ARI_leiden_noise.csv
"""

import os
import sys
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from pathlib import Path
from sklearn.metrics import adjusted_rand_score as ari, normalized_mutual_info_score as nmi

DATA = Path(sys.argv[1] if len(sys.argv) > 1 else os.environ.get('BENCH_DATA', 'data'))
OUT = Path('figure_3_data')
DS = {'pbmc': 'PBMC', 'bd_pbmc': 'BD_PBMC', 'wbc': 'WBC', 'pfc': 'PFC'}
TOOLS = ['cellbender', 'soupx', 'decontx', 'sccdc', 'scar', 'cellclear']
RES = {'leiden_res0_25': 0.25, 'leiden_res0_5': 0.5, 'leiden_res1': 1.0}
SEEDS = [1, 2, 3]


def col(o, k):
    """Read an obs column, categorical or not."""
    d = o[k]
    if isinstance(d, h5py.Group):
        cats, codes = d['categories'][:].astype(str), d['codes'][:]
        return np.where(codes < 0, 'nan', cats[np.clip(codes, 0, None)])
    return d[:].astype(str)


def obs(ds, tool):
    """Leiden clusters of a dataset and tool at all resolutions."""
    f = DATA / ds / f'{DS[ds]}_{tool}_processed.h5ad'
    if not f.exists():
        return None
    with h5py.File(f, 'r') as h:
        o = h['obs']
        return pd.DataFrame({k: col(o, k) for k in RES}, index=col(o, o.attrs['_index']))


def part1():
    """Clusters before and after correction."""
    rows = []
    for ds in DS:
        u = obs(ds, 'uncorrected')
        for tool in TOOLS:
            t = obs(ds, tool)
            if t is None:
                continue
            bc = u.index.intersection(t.index)
            for k, r in RES.items():
                a, b = u.loc[bc, k], t.loc[bc, k]
                rows.append(
                    dict(
                        dataset=ds,
                        tool=tool,
                        resolution=r,
                        n_shared=len(bc),
                        n_clust_unc=a.nunique(),
                        n_clust_tool=b.nunique(),
                        ARI=ari(a, b),
                        NMI=nmi(a, b),
                    )
                )
        print(ds, 'part 1 done', flush=True)
    pd.DataFrame(rows).round(4).to_csv(OUT / 'Supp_ARI_leiden.csv', index=False)


def part2(dsets=tuple(DS), out='Supp_ARI_leiden_noise.csv'):
    """Clusters of the uncorrected data with different seeds."""
    import igraph as ig
    import leidenalg as la

    rows = []
    for ds in dsets:
        with h5py.File(DATA / ds / f'{DS[ds]}_uncorrected_processed.h5ad', 'r') as h:
            g = h['obsp/connectivities']
            C = sp.csr_matrix(
                (g['data'][:], g['indices'][:], g['indptr'][:]), shape=tuple(g.attrs['shape'])
            )
        u = obs(ds, 'uncorrected')
        src, tgt = C.nonzero()
        w = np.asarray(C[src, tgt]).ravel()
        G = ig.Graph(n=C.shape[0], edges=np.column_stack([src, tgt]), directed=True)
        for k, r in RES.items():
            for s in [0] + SEEDS:
                # same settings as scanpy.tl.leiden
                p = la.find_partition(
                    G,
                    la.RBConfigurationVertexPartition,
                    weights=w,
                    resolution_parameter=r,
                    n_iterations=-1,
                    seed=s,
                )
                lab = np.array(p.membership).astype(str)
                rows.append(
                    dict(
                        dataset=ds,
                        resolution=r,
                        seed=s,
                        n_clust=len(set(lab)),
                        ARI_vs_stored=ari(u[k], lab),
                        NMI_vs_stored=nmi(u[k], lab),
                    )
                )
            print(ds, r, 'part 2 done', flush=True)
        del C, G
    pd.DataFrame(rows).round(4).to_csv(OUT / out, index=False)


if __name__ == '__main__':
    part1()
    part2()
