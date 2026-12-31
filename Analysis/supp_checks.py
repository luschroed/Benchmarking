"""Additional checks on the processed files.

The script has three parts, which can also be run separately:
    hgmm     Added counts of scAR on the human-mouse mixtures with a stricter selection of cells (80th
             instead of 95th percentile of the cross-species fraction, no doublets), and the metrics of
             scAR when corrected counts are capped at the raw counts
    states   Changes of the cell label within the same major cell type, for example between T cell subtypes
    tables   Number of cells, samples and cartridges per dataset, and the cartridges of the WBC cells that
             were labeled as granulocytes after scAR

Usage:
    python supp_checks.py BENCH_DATA            # all parts
    python supp_checks.py BENCH_DATA states     # one part
"""

import os
import sys
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from pathlib import Path

DATA = Path(sys.argv[1] if len(sys.argv) > 1 else os.environ.get('BENCH_DATA', 'data'))
PARTS = sys.argv[2:] or ['hgmm', 'states', 'tables']
HGMM = ['1k', '5k', '6k', '10k', '12k', '20k']
DS = {'pbmc': 'PBMC', 'bd_pbmc': 'BD_PBMC', 'wbc': 'WBC', 'pfc': 'PFC'}
TOOLS = ['cellbender', 'soupx', 'decontx', 'sccdc', 'scar', 'cellclear']
BAD = {'False', 'Unassigned', 'nan', ''}


def path(ds, tool):
    """Path of the processed file of a dataset and tool."""
    return (
        DATA / f'hgmm{ds}' / f'hgmm{ds}_{tool}_processed.h5ad'
        if ds in HGMM
        else DATA / ds / f'{DS[ds]}_{tool}_processed.h5ad'
    )


def dec(a):
    """Decode byte strings as UTF-8."""
    return np.array(
        [x.decode('utf-8') if isinstance(x, bytes) else str(x) for x in a], dtype=object
    )


def col(o, k):
    """Read a column of obs or var, categorical or not."""
    d = o[k]
    if isinstance(d, h5py.Group):
        cats, codes = dec(d['categories'][:]), d['codes'][:]
        return np.where(codes < 0, 'nan', cats[np.clip(codes, 0, None)])
    a = d[:]
    return dec(a) if a.dtype.kind in 'SOU' else a


def obs(f, keys):
    """Read selected obs columns as a data frame."""
    with h5py.File(f, 'r') as h:
        o = h['obs']
        return pd.DataFrame({k: col(o, k) for k in keys if k in o}, index=col(o, o.attrs['_index']))


def layer(h, name):
    """Read a layer as a sparse matrix."""
    g = h['layers'][name]
    return sp.csr_matrix(
        (g['data'][:], g['indices'][:], g['indptr'][:]), shape=tuple(g.attrs['shape'])
    )


def part_hgmm():
    """Added cross-species counts, sensitivity and precision of scAR, with and without capping."""
    np.seterr(divide='ignore', invalid='ignore')
    rows = []
    for k in HGMM:
        f = path(k, 'scar')
        with h5py.File(f, 'r') as h:
            genes = pd.Index(col(h['var'], h['var'].attrs['_index']))
            raw, corr = layer(h, 'raw'), layer(h, 'corr')
        o = obs(f, ['predicted_doublet', 'species_refined'])
        dbl = o['predicted_doublet'].astype(str).isin(['True', '1', '1.0']).values
        # species assignment used in Figure 2
        refined = o['species_refined'].astype(str).values
        hg = np.asarray(genes.str.contains('hg19|GRCh38'))
        mm = np.asarray(genes.str.contains('mm10|GRCm39'))
        # scAR without added counts
        clip = corr.minimum(raw)
        s = lambda X, m: np.asarray(X[:, m].sum(1)).ravel()
        r_hg, r_mm = s(raw, hg), s(raw, mm)
        # fraction of counts from the other species in every cell
        human = r_hg >= r_mm
        cross = np.where(human, r_mm, r_hg) / np.clip(r_hg + r_mm, 1, None)

        def thr(pct):
            """Cross-species fraction at a percentile, separately for human and mouse cells."""
            return np.where(
                human, np.percentile(cross[human], pct), np.percentile(cross[~human], pct)
            )

        inc = (corr - raw).maximum(0)
        S = {
            n: (s(X, hg).astype(float), s(X, mm).astype(float))
            for n, X in [('raw', raw), ('corr', corr), ('clip', clip)]
        }

        def removed(n, cells):
            """Removed counts in percent of the raw counts."""
            t = lambda k: (S[k][0] + S[k][1])[cells].sum()
            return 100 * (t('raw') - t(n)) / t('raw')

        def precision(n, cells):
            """Precision as in Figure 2.

            Ambient counts from the own species cannot be observed. They are estimated from the ratio of the
            cross-species counts, and removed counts above this estimate are treated as native.
            """
            h, m = cells & human, cells & ~human
            # human in human, mouse in mouse, human in mouse, mouse in human
            f = lambda k: (S[k][0][h].sum(), S[k][1][m].sum(), S[k][0][m].sum(), S[k][1][h].sum())
            (hh, mm_, hm, mh), c = f('raw'), f(n)
            exp_hg, exp_mm = hm / (mm_ + hm) * (hh + mh), mh / (hh + mh) * (mm_ + hm)
            tp = (hm - c[2]) + (mh - c[3]) + min(hh - c[0], exp_hg) + min(mm_ - c[1], exp_mm)
            return min(100, 100 * tp / (hh + mm_ + hm + mh - sum(c)))

        def cross_of(X, cells):
            """Counts of the other species in the selected cells."""
            return s(X[cells & human], mm).sum() + s(X[cells & ~human], hg).sum()

        for sel, cells in [
            # cells used in Figures 2 and 4B
            ('species_refined', refined != 'ambiguous'),
            # earlier, less strict threshold on the cross-species fraction
            ('fig4b_default', cross <= thr(99 if k == '1k' else 95)),
            # stricter: 80% of the cells with the lowest fraction, without doublets
            ('strict_p80_no_doublet', (cross <= thr(80)) & ~dbl),
        ]:
            inc_cross = np.concatenate([s(inc[cells & human], mm), s(inc[cells & ~human], hg)])
            rc = cross_of(raw, cells)
            rows.append(
                dict(
                    max_raw_cross_ratio=round(float(cross[cells].max()), 4),
                    **dict(
                        dataset=f'hgmm{k}',
                        selection=sel,
                        n_cells=int(cells.sum()),
                        pct_cells_cross_added=100 * (inc_cross > 0).mean(),
                        cross_added=int(inc_cross.sum()),
                        cross_added_pct_of_raw_cross=100 * inc_cross.sum() / rc,
                        sens_scar=100 * (rc - cross_of(corr, cells)) / rc,
                        sens_scar_clipped=100 * (rc - cross_of(clip, cells)) / rc,
                        removed_total_scar=removed('corr', cells),
                        removed_total_scar_clipped=removed('clip', cells),
                        prec_scar=precision('corr', cells),
                        prec_scar_clipped=precision('clip', cells),
                    ),
                )
            )
        print(k, 'ok', flush=True)
        del raw, corr, clip, inc
    d = pd.DataFrame(rows).round(3)
    d.to_csv('figure4_data/Supp_cross_species_strict.csv', index=False)
    d[d.selection == 'species_refined'].drop(columns='selection').to_csv(
        'figure2_data/Supp_scar_clipped_metrics.csv', index=False
    )
    print(d.to_string(index=False))
    m = d[(d.selection == 'species_refined') & (d.dataset != 'hgmm1k')].filter(
        regex='^(sens|removed|prec)'
    )
    print('\nMean ± SD, n = 5 (without hgmm1k):\n' + m.agg(['mean', 'std']).round(2).T.to_string())


PFC_CLASS = {
    'Oligo': 'Oligodendrocytes',
    'Astro': 'Astrocytes',
    'OPC': 'OPCs',
    'COP': 'COP',
    'Micro': 'Microglia',
    'Endo': 'Endothelial cells',
    'VLMC': 'VLMCs',
    'PC': 'Pericytes',
    'SMC': 'SMC',
    'Macro': 'Macrophages',
    'T': 'T cells',
    'B': 'B cells',
    'RB': 'Erythrocytes',
    'InN': 'Inhibitory neurons',
}


def pfc_class(lab):
    """Major cell type of a detailed PFC label."""
    w = pd.Series(lab).str.split().str[0]
    return np.where(w.str.match(r'L\d'), 'Excitatory neurons', w.map(PFC_CLASS).fillna(w)).astype(
        str
    )


def labels(ds, tool):
    """Major and detailed labels of a dataset after correction with a tool."""
    if ds == 'pfc':
        o = obs(path(ds, tool), ['celltypist_predicted_label', 'azimuth_medium', 'azimuth_fine'])
        o['fine'] = o.pop('celltypist_predicted_label')
        o['coarse'] = pfc_class(o.fine)
    else:
        o = obs(
            path(ds, tool),
            [
                'celltypist_predicted_label_coarse',
                'celltypist_predicted_label_fine',
                'azimuth_medium',
                'azimuth_fine',
            ],
        )
        o = o.rename(
            columns={
                'celltypist_predicted_label_coarse': 'coarse',
                'celltypist_predicted_label_fine': 'fine',
            }
        )
    return o


def part_states():
    """Label changes within cells that keep their major cell type."""
    rows, trans = [], []
    for ds in DS:
        u = labels(ds, 'uncorrected')
        for tool in TOOLS:
            if not path(ds, tool).exists():
                continue
            t = labels(ds, tool)
            bc = u.index.intersection(t.index)
            for ann, cc, fc in [
                ('CellTypist', 'coarse', 'fine'),
                ('Azimuth', 'azimuth_medium', 'azimuth_fine'),
            ]:
                if fc not in u or fc not in t:
                    continue
                a, b = u.loc[bc], t.loc[bc]
                ok = ~a[cc].isin(BAD) & ~b[cc].isin(BAD) & ~a[fc].isin(BAD) & ~b[fc].isin(BAD)
                # same major cell type before and after correction
                same = ok & (a[cc] == b[cc])
                for cls, n in a.loc[same, cc].value_counts().items():
                    if n < 200:
                        continue
                    m = same & (a[cc] == cls)
                    rows.append(
                        dict(
                            dataset=ds,
                            tool=tool,
                            annotator=ann,
                            major_class=cls,
                            n_cells=int(n),
                            pct_class_changed=round(
                                100
                                * (ok & (a[cc] == cls) & (b[cc] != cls)).sum()
                                / max((ok & (a[cc] == cls)).sum(), 1),
                                3,
                            ),
                            pct_state_changed=round(100 * (a.loc[m, fc] != b.loc[m, fc]).mean(), 3),
                        )
                    )
                    if ann == 'CellTypist':
                        x = pd.crosstab(a.loc[m, fc], b.loc[m, fc]).stack()
                        x = x[[i != j for i, j in x.index]].sort_values(ascending=False).head(5)
                        trans += [
                            dict(
                                dataset=ds,
                                tool=tool,
                                major_class=cls,
                                uncorrected=i,
                                corrected=j,
                                n=int(v),
                                pct_of_class=round(100 * v / n, 3),
                            )
                            for (i, j), v in x.items()
                        ]
            print(ds, tool, 'ok', flush=True)
    d = pd.DataFrame(rows)
    d.to_csv('figure_3_data/Supp_state_switches.csv', index=False)
    pd.DataFrame(trans).to_csv('figure_3_data/Supp_state_transitions_top.csv', index=False)
    key = d[
        (d.annotator == 'CellTypist')
        & d.major_class.isin(['T cells', 'Excitatory neurons', 'Inhibitory neurons', 'Monocytes'])
    ]
    print(
        key.pivot_table(
            index='tool', columns=['dataset', 'major_class'], values='pct_state_changed'
        )
        .round(1)
        .T.to_string()
    )


def part_tables():
    """Cells, samples and cartridges per dataset."""
    rows = []
    sample_col = {'pbmc': 'sample', 'bd_pbmc': 'sample', 'pfc': 'batch', 'wbc': 'sample_id'}
    for ds in HGMM + list(DS):
        r = {'dataset': f'hgmm{ds}' if ds in HGMM else ds}
        for tool in ['uncorrected'] + TOOLS:
            f = path(ds, tool)
            if f.exists():
                with h5py.File(f, 'r') as h:
                    r[f'n_{tool}'] = h['obs'][h['obs'].attrs['_index']].shape[0]
        if ds in DS:
            o = obs(path(ds, 'uncorrected'), [sample_col[ds], 'Cartridge'])
            r['n_samples'] = o[sample_col[ds]].nunique()
            if 'Cartridge' in o:
                r['n_cartridges'] = o['Cartridge'].nunique()
        rows.append(r)
    Path('tables').mkdir(exist_ok=True)
    d = pd.DataFrame(rows)
    d.to_csv('tables/datasets_cell_counts.csv', index=False)
    print(d.to_string(index=False))
    # cartridges of the granulocytes after scAR compared with all cells
    s = obs(path('wbc', 'scar'), ['celltypist_predicted_label_coarse'])
    u = obs(path('wbc', 'uncorrected'), ['Cartridge'])
    g = s.index[s.celltypist_predicted_label_coarse == 'Granulocytes'].intersection(u.index)
    c = (
        pd.DataFrame(
            {
                'all_cells_pct': 100 * u.Cartridge.value_counts(normalize=True),
                'scar_granulocytes_n': u.loc[g, 'Cartridge'].value_counts(),
            }
        )
        .fillna(0)
        .round(2)
    )
    c.to_csv('figure4_data/Supp_wbc_granulocytes_cartridge.csv')
    print(f'\n{len(g)} scAR granulocytes by cartridge:\n', c.to_string())


for p in PARTS:
    {'hgmm': part_hgmm, 'states': part_states, 'tables': part_tables}[p]()
