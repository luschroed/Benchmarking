"""Differential expression before and after correction.

Counts are summed per sample and cell type (pseudobulk) and tested with the quasi-likelihood F-test in edgeR:
    WBC    T cells and Monocytes, CD20-TCB against control, paired by donor and time point (6 pairs, 2 donors)
    PFC    Excitatory neurons, Astrocytes and Microglia, donors of 12 years and older against donors
           between 1 month and 1 year (7 against 7)
All tools are compared on the same cells and genes and with the cell types of the uncorrected data, so
only the counts differ. Genes are significant with FDR < 0.05 and |log2FC| >= 1.

Genes of other cell types ("foreign") are at least 10 times higher in another cell type of the uncorrected
data. If they are significant, this can be caused by ambient RNA, but it can also be real.

Usage:
    python de_analysis.py              # all tools, pooled correction as in the main analysis
    python de_analysis.py per_donor    # PFC, pooled and separate correction (needs pfc_per_donor.py)
Needs:   R, edgeR is installed if it is missing
Output:  figure_3_data/Supp_de_summary.csv, Supp_de_genes.csv.gz or Supp_de_per_donor_*

Columns of the summary:
    unsupported         significant genes with log2FC < 0.5 in the same direction in uncorrected data, or not tested there
    foreign_left_*      remaining counts of foreign genes in % (median across samples) per group
"""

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
from decontx_no_background import RSCRIPT

OUT = Path('figure_3_data')
PB = OUT / 'de_pseudobulk'
TOOLS = ['uncorrected', 'cellbender', 'soupx', 'decontx', 'sccdc', 'scar', 'cellclear']
# age of the PFC donors in months (m) and years (y)
YOUNG = ['1m', '2m', '3m', '4m', '6m', '10m', '1y']
OLD = ['12y', '14y', '16y', '17y', '20y', '25y', '40y']
SAMPLE = {'wbc': 'sample_name', 'pfc': 'age'}
TYPES = {'wbc': ['T cells', 'Monocytes'], 'pfc': ['Excitatory neurons', 'Astrocytes', 'Microglia']}
# minimum number of cells per sample, fold difference that defines foreign genes
MIN_CELLS, FOLD = 20, 10

R_CODE = r"""
d <- commandArgs(TRUE)[1]
if (!requireNamespace("edgeR", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = "https://cloud.r-project.org")
  BiocManager::install("edgeR", ask = FALSE, update = FALSE)
}
suppressMessages(library(edgeR))
s <- read.csv(file.path(d, "samples.csv"), stringsAsFactors = TRUE)
s$group <- factor(s$group, levels = c("ref", "test"))
design <- if (nlevels(factor(s$block)) > 1) model.matrix(~ block + group, s) else model.matrix(~ group, s)
for (f in list.files(d, pattern = "^counts_.*\\.csv$", full.names = TRUE)) {
  y <- DGEList(as.matrix(read.csv(f, row.names = 1, check.names = FALSE)))
  y <- y[filterByExpr(y, group = s$group), , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  fit <- glmQLFit(estimateDisp(y, design, robust = TRUE), design, robust = TRUE)
  write.csv(topTags(glmQLFTest(fit), n = Inf, sort.by = "none")$table, sub("counts_", "res_", f))
}
"""


def groups(ds):
    """Cells, genes and tools used for the comparisons of a dataset.

    Only cells and genes that are present for every tool are kept.
    """
    lab, _ = f3.uncorrected_labels(ds)
    lab = lab.astype(str)
    with h5py.File(f3.h5(ds, 'uncorrected'), 'r') as h:
        c = pd.DataFrame(
            {'type': lab, 'sample': np.asarray(f3.read_elem(h['obs'][SAMPLE[ds]])).astype(str)},
            index=lab.index,
        )
    var, tools = None, [t for t in TOOLS if f3.h5(ds, t).exists()]
    for t in tools:
        with h5py.File(f3.h5(ds, t), 'r') as h:
            o, v = f3.df_index(h, 'obs'), f3.df_index(h, 'var')
        c = c[c.index.isin(o)]
        var = v if var is None else var[var.isin(v)]
    if ds == 'wbc':
        # sample names such as 6h_IncCtl_Donor3
        p = c['sample'].str.split('_', expand=True)
        ok = p[0].isin(['2h', '6h', '20h']) & p[2].isin(['Donor3', 'Donor4'])
        c['block'], c['group'] = p[0] + '_' + p[2], np.where(p[1] == 'CD20TCB', 'test', 'ref')
    else:
        ok = c['sample'].isin(YOUNG + OLD)
        c['block'], c['group'] = 'none', np.where(c['sample'].isin(OLD), 'test', 'ref')
    return c[ok], var, tools


def pseudobulk(ds, tool, c, var, keys, step=50_000_000):
    """Sum per cell type, sample and gene. The matrix is read in blocks, and the result is stored for the next run."""
    f = PB / f'{ds}_{tool}.pkl'
    if f.exists():
        return pd.read_pickle(f)
    t = time.time()
    with h5py.File(f3.h5(ds, tool), 'r') as h:
        g = h['layers/raw' if tool == 'uncorrected' else 'layers/corr']
        o, v = f3.df_index(h, 'obs'), f3.df_index(h, 'var')
        enc = g.attrs['encoding-type']
        assert (enc.decode() if isinstance(enc, bytes) else enc) == 'csr_matrix'
        grp = (
            pd.Series(
                keys.get_indexer(pd.MultiIndex.from_frame(c[['type', 'sample']])), index=c.index
            )
            .reindex(o)
            .fillna(-1)
            .to_numpy(int)
        )
        ip, n = g['indptr'][:].astype(np.int64), len(v)
        S = np.zeros(len(keys) * n)
        for a in range(0, int(ip[-1]), step):
            b = min(a + step, int(ip[-1]))
            r0, r1 = np.searchsorted(ip, a, 'right') - 1, np.searchsorted(ip, b, 'left')
            # group of every stored value in this block
            k = grp[np.repeat(np.arange(r0, r1), np.diff(np.clip(ip[r0 : r1 + 1], a, b)))]
            m = k >= 0
            S += np.bincount(
                k[m] * n + g['indices'][a:b][m], np.rint(g['data'][a:b][m]), minlength=len(S)
            )
    P = pd.DataFrame(S.reshape(len(keys), n), index=keys, columns=v)[var]
    tmp = f.with_suffix('.tmp')
    P.to_pickle(tmp)
    tmp.replace(f)
    print(f'  {ds} {tool}: {(time.time() - t) / 60:.1f} min', flush=True)
    return P


def edger(P, ct, meta):
    """Run edgeR for one cell type and all tools. Returns one result table per tool."""
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        (d / 'run.R').write_text(R_CODE)
        meta.to_csv(d / 'samples.csv')
        for t, X in P.items():
            X.loc[ct].loc[meta.index].T.to_csv(d / f'counts_{t}.csv')
        subprocess.run([RSCRIPT, str(d / 'run.R'), str(d)], check=True)
        return {t: pd.read_csv(d / f'res_{t}.csv', index_col=0) for t in P}


def per_donor_pseudobulks():
    """Pseudobulk counts of PFC after pooled and separate correction, on the same cells."""
    import gc
    import pfc_per_donor as pp

    c, _, _ = groups('pfc')
    _, var = f3.uncorrected_labels('pfc')
    src, names = {}, {}
    for t in pp.TOOLS:
        if (
            t != 'cellbender'
            and sum(
                p.stem != 'pooled' and not p.stem.startswith('tmp_')
                for p in (pp.WORK / t).glob('*.npz')
            )
            < 23
        ):
            print(f'{t}: not finished for all 23 donors, left out')
            continue
        for name, get in [
            (t, lambda t=t: pp.pooled(t)),
            (f'{t} per donor', lambda t=t: pp.per_donor(t, var)),
        ]:
            M, n = get()
            assert M is not None and M.shape[1] == len(
                var
            ), f'{name}: matrix is missing or genes do not match'
            src[name] = PB / f'tmp_{name.replace(" ", "_")}.npz'
            M.data = np.rint(M.data)
            i = n.get_indexer(c.index)
            ok = i >= 0
            sp.save_npz(src[name], M[i[ok]], compressed=False)
            names[name] = c.index[ok]
            print(f'  {name}: loaded', flush=True)
            del M
            gc.collect()
    for n in names.values():
        c = c[c.index.isin(n)]
    keys = c.groupby(['type', 'sample']).size().index
    code = keys.get_indexer(pd.MultiIndex.from_frame(c[['type', 'sample']]))
    G = sp.csr_matrix((np.ones(len(c)), (code, np.arange(len(c)))), shape=(len(keys), len(c)))
    P = {}
    for name in ['uncorrected', *src]:
        X = (
            pp.layer('uncorrected', 'raw')[0][
                f3.uncorrected_labels('pfc')[0].index.get_indexer(c.index)
            ]
            if name == 'uncorrected'
            else sp.load_npz(src[name])[names[name].get_indexer(c.index)]
        )
        P[name] = pd.DataFrame((G @ X).toarray(), index=keys, columns=var)
        del X
        gc.collect()
    for f in src.values():
        f.unlink()
    return c, P


def foreign_genes(raw, ct, n_cells):
    """Genes with at least 10-fold higher expression in another cell type (at least 200 cells and 10 CPM)."""
    s = raw.groupby(level=0).sum()
    s = s[n_cells.groupby(level=0).sum().reindex(s.index) >= 200]
    cpm = s.div(s.sum(1), axis=0) * 1e6
    best = cpm.drop(ct).max()
    return best.index[(best >= FOLD * cpm.loc[ct]) & (best >= 10)]


def compare(ds, c, P, rows, genes):
    """Test all cell types of a dataset and compare every tool with the uncorrected data."""
    n_cells = c.groupby(['type', 'sample']).size()
    info = c.drop_duplicates('sample').set_index('sample')[['group', 'block']]
    assert all(
        p.index.equals(n_cells.index) for p in P.values()
    ), f'stored pseudobulk counts do not match, please empty {PB}'
    for ct in TYPES[ds]:
        meta = info.loc[[s for s in info.index if n_cells.get((ct, s), 0) >= MIN_CELLS]].copy()
        if ds == 'wbc':
            # keep complete pairs only
            meta = meta[meta.groupby('block').group.transform('nunique') == 2]
        res = edger(P, ct, meta)
        u = res['uncorrected']
        far = foreign_genes(P['uncorrected'], ct, n_cells)
        sig = {t: set(r.index[(r.FDR < 0.05) & (r.logFC.abs() >= 1)]) for t, r in res.items()}
        U = sig['uncorrected']
        for t, r in res.items():
            both = r.index.intersection(u.index)
            shared, S = sig[t] & U, sig[t]
            d = np.sign(r.logFC[list(S)])
            # significant genes without support in the uncorrected data
            weak = (u.logFC.reindex(d.index) * d).fillna(0) < 0.5
            left = 100 * P[t].loc[ct][far].sum(axis=1) / P['uncorrected'].loc[ct][far].sum(axis=1)
            left = left[meta.index].groupby(meta.group).median()
            rows.append(
                dict(
                    dataset=ds,
                    cell_type=ct,
                    tool=t,
                    n_ref=int((meta.group == 'ref').sum()),
                    n_test=int((meta.group == 'test').sum()),
                    genes_tested=len(r),
                    de_genes=len(S),
                    kept_pct=100 * len(shared) / max(len(U), 1),
                    lost=len(U - S),
                    gained=len(S - U),
                    unsupported=int(weak.sum()),
                    unsupported_pct=100 * weak.mean() if len(S) else 0,
                    sign_flips=int(
                        (np.sign(r.logFC[list(shared)]) != np.sign(u.logFC[list(shared)])).sum()
                    ),
                    rho_logFC=r.logFC[both].corr(u.logFC[both], method='spearman'),
                    foreign_de=len(S & set(far)),
                    foreign_de_pct=100 * len(S & set(far)) / max(len(S), 1),
                    foreign_left_ref=left['ref'],
                    foreign_left_test=left['test'],
                )
            )
            genes.append(
                r.assign(dataset=ds, cell_type=ct, tool=t, foreign=r.index.isin(far))
                .rename_axis('gene')
                .reset_index()
            )
        print(
            f'\n{ds}, {ct}\n'
            + pd.DataFrame(rows[-len(res) :])
            .drop(columns=['dataset', 'cell_type'])
            .round(2)
            .to_string(index=False)
            + '\n',
            flush=True,
        )


def main(mode):
    """Run the comparisons and write the tables."""
    PB.mkdir(parents=True, exist_ok=True)
    rows, genes, name = [], [], 'Supp_de'
    if mode == 'per_donor':
        name = 'Supp_de_per_donor'
        compare('pfc', *per_donor_pseudobulks(), rows, genes)
    else:
        for ds in ['wbc', 'pfc']:
            c, var, tools = groups(ds)
            keys = c.groupby(['type', 'sample']).size().index
            print(f'{ds}: {len(c):,} cells, {len(var):,} genes, tools {tools}', flush=True)
            compare(ds, c, {t: pseudobulk(ds, t, c, var, keys) for t in tools}, rows, genes)
    pd.DataFrame(rows).round(3).to_csv(OUT / f'{name}_summary.csv', index=False)
    pd.concat(genes).to_csv(OUT / f'{name}_genes.csv.gz', index=False, float_format='%.4g')
    print('written:', OUT / f'{name}_summary.csv')


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else '')
