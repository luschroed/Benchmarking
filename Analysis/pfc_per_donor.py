"""PFC corrected for all donors together (main analysis) or separately for each of the 23 donors.

The steps are run one after the other. Donors that are already done are skipped, so every step can be
stopped and started again:
    python pfc_per_donor.py decontx    # R with decontX, uses the raw matrix of the donor
    python pfc_per_donor.py soupx      # R with SoupX, profile from the cells of the donor
    python pfc_per_donor.py scar       # scAR environment, GPU, about 26 h
    python pfc_per_donor.py eval       # CellTypist, compares all tools that are available

CellBender was run with Processing/complex_cellbender_per_donor.ipynb. Its output is read from pfc_cellbender_batches.tar.gz in
the data folder.

Cells, versions and parameters are the same as in the pooled runs. For SoupX, the pooled run is repeated
with the same clusters, because the clusters would otherwise differ as well.

Output:  figure_3_data/Supp_pfc_per_donor.csv, figure_3_data/Supp_pfc_per_donor_by_donor.csv
"""

import gc
import os
import subprocess
import sys
import tarfile
import tempfile
import time
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
import fig3_marker_enrichment as f3

DATA = f3.DATA
WORK = DATA / 'pfc_batches'
RAW = Path('gpu_test/data/pfc/PFC_raw.h5ad')
TAR = DATA / 'pfc_cellbender_batches.tar.gz'
OUT = Path('figure_3_data/Supp_pfc_per_donor.csv')
TOOLS = ['cellbender', 'soupx', 'decontx', 'scar']


def layer(tool, name):
    """A layer of the processed file with its cell and gene names."""
    with h5py.File(f3.h5('pfc', tool), 'r') as h:
        return (
            f3.read_elem(h[f'layers/{name}']).tocsr().astype(np.float32),
            f3.df_index(h, 'obs'),
            f3.df_index(h, 'var'),
        )


def cells_and_donors():
    """Raw counts of all cells, cell names, gene names and the donor of every cell."""
    X, cells, var = layer('uncorrected', 'raw')
    return X, cells, var, np.array([c.split('-', 1)[1] for c in cells])


class RawDroplets:
    """Raw matrix with access to the droplets of one donor. The donors are stored one after the other."""

    def __init__(self):
        self.h = h5py.File(RAW, 'r')
        g = self.h['obs/batch']
        self.names = [x.decode() if isinstance(x, bytes) else str(x) for x in g['categories'][:]]
        codes = g['codes'][:]
        cut = np.r_[0, np.flatnonzero(np.diff(codes)) + 1, len(codes)]
        self.range = {self.names[codes[a]]: (int(a), int(b)) for a, b in zip(cut[:-1], cut[1:])}
        assert len(self.range) == len(cut) - 1, 'droplets of a donor are not stored together'
        self.var = f3.df_index(self.h, 'var')
        self.shape = tuple(self.h['X'].attrs['shape'])

    def get(self, donor):
        """Droplets of a donor with at least one count, and their names."""
        a, b = self.range[donor]
        X, idx = self.h['X'], self.h['obs'][self.h['obs'].attrs['_index']].asstr()
        ip = X['indptr'][a : b + 1].astype(np.int64)
        s, e = ip[0], ip[-1]
        keep = np.flatnonzero(np.diff(ip) > 0)
        M = sp.csr_matrix(
            (X['data'][s:e].astype(np.float32), X['indices'][s:e], np.r_[ip[keep] - s, e - s]),
            shape=(len(keep), self.shape[1]),
        )
        names = np.concatenate(
            [
                idx[a + i : min(a + i + 500_000, b)].astype(str)[
                    keep[(keep >= i) & (keep < i + 500_000)] - i
                ]
                for i in range(0, b - a, 500_000)
            ]
        )
        return M, names


def save(tool, donor, X, cells):
    """Store a corrected matrix. The file gets its final name last, so an interrupted run leaves no incomplete result."""
    d = WORK / tool
    d.mkdir(parents=True, exist_ok=True)
    tmp = d / f'tmp_{donor}.npz'
    sp.save_npz(tmp, X.tocsr().astype(np.float32))
    pd.Series(cells).to_csv(d / f'{donor}.txt', index=False, header=False)
    tmp.replace(d / f'{donor}.npz')


def ready(tool, donor):
    """True if the donor has already been corrected with this tool."""
    return (WORK / tool / f'{donor}.npz').exists()


def r_result(d, shape, dtype):
    """Read the matrix written by the R script."""
    return sp.csr_matrix(
        (
            np.fromfile(d / 'out.x', dtype),
            np.fromfile(d / 'out.i', '<i4'),
            np.fromfile(d / 'out.p', '<i4'),
        ),
        shape=shape,
    )


def run_decontx():
    """DecontX for every donor."""
    from decontx_no_background import R_CODE, RSCRIPT, write

    X, cells, var, donors = cells_and_donors()
    raw = RawDroplets()
    assert (raw.var == var).all()
    for n, donor in enumerate(pd.unique(donors), 1):
        if ready('decontx', donor):
            continue
        t, m = time.time(), donors == donor
        with tempfile.TemporaryDirectory(dir=WORK) as tmp:
            d = Path(tmp)
            (d / 'run.R').write_text(R_CODE, encoding='utf-8')
            (d / 'genes').write_text('\n'.join(var) + '\n')
            write(X[m], cells[m], 'cells', d)
            R, names = raw.get(donor)
            write(R, names, 'raw', d)
            del R, names
            gc.collect()
            subprocess.run([RSCRIPT, str(d / 'run.R'), str(d), 'full'], check=True)
            C = r_result(d, (int(m.sum()), len(var)), '<f8')
        save('decontx', donor, C, cells[m])
        print(
            f'[{n}/23] {donor}: {m.sum():,} cells, {100 * (1 - C.sum() / X[m].sum()):.1f}% removed, {(time.time() - t) / 60:.1f} min',
            flush=True,
        )


def run_soupx():
    """SoupX for every donor and once for all donors together."""
    from decontx_no_background import RSCRIPT, write
    from soupx_background import R_CODE

    R_INT = R_CODE.replace('writeBin(as.numeric(out@x)', 'writeBin(as.integer(out@x)')
    X, cells, var, donors = cells_and_donors()
    with h5py.File(f3.h5('pfc', 'uncorrected'), 'r') as h:
        cl = np.asarray(f3.read_elem(h['obs/leiden_res1'])).astype(str)
    for n, donor in enumerate([*pd.unique(donors), 'pooled'], 1):
        if ready('soupx', donor):
            continue
        t, m = time.time(), (donors == donor) if donor != 'pooled' else np.ones(len(cells), bool)
        with tempfile.TemporaryDirectory(dir=WORK) as tmp:
            d = Path(tmp)
            (d / 'run.R').write_text(R_INT, encoding='utf-8')
            (d / 'genes').write_text('\n'.join(var) + '\n')
            write(X[m], cells[m], 'cells', d)
            (d / 'clusters').write_text('\n'.join(cl[m]) + '\n')
            np.asarray(X[m].sum(0, dtype=float)).ravel().astype('<f8').tofile(d / 'soup')
            # SoupX stops if it finds no suitable markers
            if subprocess.run([RSCRIPT, str(d / 'run.R'), str(d)]).returncode:
                print(
                    f'[{n}/24] {donor}: SoupX failed (see message above), donor is left out',
                    flush=True,
                )
                continue
            C, rho = r_result(d, (int(m.sum()), len(var)), '<i4'), float(
                (d / 'info').read_text().split()[0]
            )
        save('soupx', donor, C, cells[m])
        print(
            f'[{n}/24] {donor}: {m.sum():,} cells, rho {rho:.3f}, {100 * (1 - C.sum() / X[m].sum()):.1f}% removed, {(time.time() - t) / 60:.1f} min',
            flush=True,
        )


def scar_one(donor):
    """scAR for one donor, with the same settings as in gpu_test/run_all_scar.py. Runs in its own process."""
    import matplotlib

    matplotlib.use('Agg')
    import anndata as ad
    from scar import model, setup_anndata

    if np.dtype(int).itemsize < 8:
        sys.exit('numpy < 2 uses 32-bit integers on Windows, please use numpy >= 2')
    X, cells, var, donors = cells_and_donors()
    m = donors == donor
    X, cells = X[m], cells[m]
    R, names = RawDroplets().get(donor)
    v = lambda: pd.DataFrame({'feature_types': 'Gene Expression'}, index=var)
    adata, raw = ad.AnnData(X, obs=pd.DataFrame(index=cells), var=v()), ad.AnnData(
        R, obs=pd.DataFrame(index=names), var=v()
    )
    setup_anndata(adata=adata, raw_adata=raw, prob=0.995, kneeplot=False)
    del raw, R
    gc.collect()
    amb = adata.uns['ambient_profile_Gene Expression'].reindex(adata.var_names).fillna(0)
    s = model(
        raw_count=adata,
        ambient_profile=amb,
        feature_type='mRNA',
        sparsity=1,
        device=os.environ.get('SCAR_DEVICE', 'cuda'),
    )
    s.train(epochs=200, batch_size=64, verbose=False)
    s.inference()
    save('scar', donor, sp.csr_matrix(s.native_counts), cells)


def run_scar():
    """scAR for every donor, starting with the smallest."""
    if os.name == 'nt':
        import ctypes

        # keep Windows from going to sleep during the run
        ctypes.windll.kernel32.SetThreadExecutionState(0x80000000 | 0x00000001)
    with h5py.File(f3.h5('pfc', 'uncorrected'), 'r') as h:
        n_cells = pd.Series([c.split('-', 1)[1] for c in f3.df_index(h, 'obs')]).value_counts()
    for n, donor in enumerate(n_cells.index[::-1], 1):
        if ready('scar', donor):
            continue
        t = time.time()
        print(
            f'[{n}/23] {donor}: {n_cells[donor]:,} cells, started {time.strftime("%Y-%m-%d %H:%M")}',
            flush=True,
        )
        subprocess.run([sys.executable, __file__, 'scar_one', donor], check=True)
        print(f'        done after {(time.time() - t) / 60:.0f} min', flush=True)


def cellbender_donors(var):
    """Combine the CellBender results of all donors, with the genes in the order of the main analysis."""
    d = WORK / 'cellbender_h5'
    d.mkdir(parents=True, exist_ok=True)
    if len(list(d.glob('*_filtered.h5'))) < 23:
        print('extracting CellBender results', flush=True)
        with tarfile.open(TAR) as t:
            for m in t:
                if m.name.endswith('_filtered.h5'):
                    (d / Path(m.name).name).write_bytes(t.extractfile(m).read())
    with h5py.File(f3.h5('pfc', 'uncorrected'), 'r') as h:
        ids = pd.Index(np.asarray(f3.read_elem(h['var/gene_ids'])).astype(str))
    Xs, names = [], []
    for f in sorted(d.glob('*_filtered.h5')):
        donor = f.name.replace('_cellbender_filtered.h5', '')
        donor = donor[:-2] if donor.endswith('_a') else donor
        with h5py.File(f, 'r') as h:
            g = h['matrix']
            n_genes, n = g['shape'][:]
            M = sp.csr_matrix(
                (g['data'][:].astype(np.float32), g['indices'][:], g['indptr'][:]),
                shape=(n, n_genes),
            )
            pos = pd.Index(g['features/id'].asstr()[:]).get_indexer(ids)
            assert (pos >= 0).all(), f'genes missing in {f.name}'
            Xs.append(M[:, pos])
            names += [b.split('-')[0] + '-' + donor for b in g['barcodes'].asstr()[:]]
    return sp.vstack(Xs, format='csr'), pd.Index(names)


def per_donor(tool, var):
    """Matrix corrected per donor and its cell names."""
    if tool == 'cellbender':
        return cellbender_donors(var) if TAR.exists() else (None, None)
    f = sorted(
        p
        for p in (WORK / tool).glob('*.npz')
        if p.stem != 'pooled' and not p.stem.startswith('tmp_')
    )
    if len(f) < 23:
        print(f'{tool}: {len(f)} of 23 donors available', flush=True)
    if not f:
        return None, None
    return sp.vstack([sp.load_npz(p) for p in f], format='csr'), pd.Index(
        np.concatenate([np.loadtxt(p.with_suffix('.txt'), dtype=str, ndmin=1) for p in f])
    )


def pooled(tool):
    """Matrix corrected for all donors together and its cell names."""
    if tool != 'soupx':
        return layer(tool, 'corr')[:2]
    p = WORK / 'soupx' / 'pooled.npz'
    return sp.load_npz(p), pd.Index(np.loadtxt(p.with_suffix('.txt'), dtype=str))


def evaluate():
    """Compare pooled and separate correction on shared cells.

    Reported are removed and added counts, directed marker removal and the share of changed cell labels.
    """
    from soupx_complex import annotate, directed_removal

    raw, cells, var, donors = cells_and_donors()
    unc = f3.uncorrected_labels('pfc')[0].reindex(cells).to_numpy()
    print(
        f'Check: labels of the raw counts match the stored labels for {100 * (annotate(raw, var, "pfc") == unc).mean():.2f}% of the cells',
        flush=True,
    )
    rows, by = [], []
    for tool in TOOLS:
        D, dn = per_donor(tool, var)
        if D is None or (tool == 'soupx' and not ready('soupx', 'pooled')):
            print(f'{tool}: not available yet', flush=True)
            continue
        P, pn = pooled(tool)
        sh = cells[cells.isin(pn) & cells.isin(dn)]
        i = cells.get_indexer(sh)
        r, u, don = raw[i], unc[i], donors[i]
        lab, tot = {}, {'raw': np.asarray(r.sum(1, dtype=float)).ravel()}
        for v, M, nm in [('pooled', P, pn), ('per donor', D, dn)]:
            C = M[nm.get_indexer(sh)]
            # rounded like the matrices of the main analysis
            C.data = np.rint(C.data)
            C.eliminate_zeros()
            diff = (C - r).tocsr()
            lab[v] = annotate(C, var, 'pfc')
            tot[v] = np.asarray(C.sum(1, dtype=float)).ravel()
            share, n = directed_removal(r, C, var, 'pfc', u)
            rows.append(
                dict(
                    tool=tool,
                    mode=v,
                    n_cells=len(sh),
                    n_donors=len(set(don)),
                    pct_removed=-100 * diff.data[diff.data < 0].sum(dtype=float) / tot['raw'].sum(),
                    pct_added=100 * diff.data[diff.data > 0].sum(dtype=float) / tot['raw'].sum(),
                    directed_removal=share,
                    n_markers=n,
                    label_changed_pct=100 * (lab[v] != u).mean(),
                )
            )
            del C, diff
            gc.collect()
        dis = 100 * (lab['pooled'] != lab['per donor']).mean()
        rows[-1]['label_disagreement_pct'] = rows[-2]['label_disagreement_pct'] = dis
        for d in pd.unique(don):
            m = don == d
            by.append(
                dict(
                    tool=tool,
                    donor=d,
                    n_cells=int(m.sum()),
                    **{
                        f'{k}_{v.replace(" ", "_")}': x
                        for v in lab
                        for k, x in [
                            ('net_removed', 100 * (1 - tot[v][m].sum() / tot['raw'][m].sum())),
                            ('label_changed', 100 * (lab[v][m] != u[m]).mean()),
                        ]
                    },
                )
            )
        print(pd.DataFrame(rows[-2:]).round(2).to_string(index=False), flush=True)
        del P, D, r
        gc.collect()
        pd.DataFrame(rows).round(3).to_csv(OUT, index=False)
        pd.DataFrame(by).round(2).to_csv(OUT.with_name(OUT.stem + '_by_donor.csv'), index=False)
    t = (
        pd.DataFrame(rows)
        .pivot(index='tool', columns='mode', values='label_changed_pct')
        .reindex([x for x in TOOLS if x in {r['tool'] for r in rows}])
    )
    t['difference'] = t['per donor'] - t['pooled']
    same = list(t['pooled'].sort_values().index) == list(t['per donor'].sort_values().index)
    print('\nChanged labels compared with uncorrected data (%):\n' + t.round(2).to_string())
    print(
        f'Largest difference {t.difference.abs().max():.2f} percentage points, ranking of the tools {"unchanged" if same else "changed"}'
    )


if __name__ == '__main__':
    WORK.mkdir(parents=True, exist_ok=True)
    step = sys.argv[1] if len(sys.argv) > 1 else ''
    steps = {'decontx': run_decontx, 'soupx': run_soupx, 'scar': run_scar, 'eval': evaluate}
    if step == 'scar_one':
        scar_one(sys.argv[2])
    elif step in steps:
        steps[step]()
    else:
        sys.exit(__doc__)
