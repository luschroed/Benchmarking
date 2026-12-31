"""Influence of doublets on marker removal and cell labels.

The main analysis uses all cells of the processed files. Here it is repeated without the doublets found
by Scrublet in the uncorrected data, and both results are compared.

Usage:
    python doublet_check.py            # all datasets, about 10 min
    python doublet_check.py --hgmm     # only count doublets in the human-mouse mixtures
Needs:   figure_3_data/marker_enrichment_long.csv and the *_percell_v2.pkl files from Figure_3.ipynb
Output:  figure_3_data/Supp_doublet_check.csv
"""

import sys
import h5py
import numpy as np
import pandas as pd
import fig3_marker_enrichment as fm

OUT = fm.OUT.parent
LONG = OUT / 'marker_enrichment_singlets_long.csv'


def is_doublet(path, extra=None):
    """Doublet calls per cell, optionally with another obs column."""
    with h5py.File(path, 'r') as f:
        d = pd.Series(
            np.asarray(fm.read_elem(f['obs']['predicted_doublet'])).astype(str),
            index=fm.df_index(f, 'obs'),
        )
        e = np.asarray(fm.read_elem(f['obs'][extra])).astype(str) if extra else None
    return d.isin(['True', '1', '1.0']), e


def directed(path):
    """Median directed marker removal per dataset and tool, with the same filters as in Figure 3."""
    w = pd.read_csv(path).pivot_table(
        index=['dataset', 'tool', 'group', 'gene'],
        columns='side',
        values=['raw', 'corr', 'n_cells', 'n_detected_raw'],
    )
    w.columns = ['_'.join(c) for c in w.columns]
    w = w[(w.n_detected_raw_in / w.n_cells_in >= 0.1) & (w.raw_out >= 50)]
    out = (100 * (w.raw_out - w.corr_out) / w.raw_out).clip(lower=0)
    inn = 100 * (w.corr_in - w.raw_in).abs() / w.raw_in
    s = (100 * out / (out + inn)).where(out + inn >= 1).groupby(['dataset', 'tool'])
    return s.median().where(s.count() >= 10)


print('hgmm: doublets among the analyzed cells (without ambiguous cells)')
for k in ['1k', '5k', '6k', '10k', '12k', '20k']:
    # The SoupX files contain the same cells as the uncorrected data.
    p = fm.DATA / f'hgmm{k}' / f'hgmm{k}_soupx_processed.h5ad'
    if p.exists():
        d, sp = is_doublet(p, 'species_refined')
        keep = sp != 'ambiguous'
        print(f'  hgmm{k:<4} {int(d.values[keep].sum()):>5} of {int(keep.sum()):,}')
    else:
        print(f'  hgmm{k:<4} file missing: {p}')
if '--hgmm' in sys.argv:
    sys.exit()

dbl, rows = {}, []
print('\nBlood and brain: doublets in the uncorrected data')
for ds in fm.DATASETS:
    dbl[ds], _ = is_doublet(fm.h5(ds, 'uncorrected'))
    print(
        f'  {ds:<8} {int(dbl[ds].sum()):>6,} of {len(dbl[ds]):,} ({100 * dbl[ds].mean():.1f}%), singlets {int((~dbl[ds]).sum()):,}'
    )
    c = pd.read_pickle(OUT / f'{ds}_percell_v2.pkl')
    lab = {t: g.set_index('barcode').lab.astype(str) for t, g in c.groupby('tool', observed=True)}
    for t in [x for x in fm.TOOLS if x in lab]:
        a, b = lab['uncorrected'].align(lab[t], join='inner')
        s, ch = ~dbl[ds].reindex(a.index).values.astype(bool), (a != b).values
        rows.append(
            {
                'dataset': ds,
                'tool': t,
                'label_change_all': 100 * ch.mean(),
                'label_change_singlets': 100 * ch[s].mean(),
            }
        )
    if ds == 'wbc':
        g = lab['scar'].index[lab['scar'] == 'Granulocytes']
        print(
            f'  wbc: {len(g)} granulocytes after scAR, of these doublets: {int(dbl[ds].reindex(g).sum())}'
        )
res = pd.DataFrame(rows).set_index(['dataset', 'tool'])

print('\nMarker genes with singlets only:')
LONG.unlink(missing_ok=True)
orig = fm.uncorrected_labels


def singlets(ds):
    """Labels of the uncorrected data without doublets."""
    lab, var = orig(ds)
    return lab[~dbl[ds].reindex(lab.index).values.astype(bool)], var


# Run the marker analysis again, now restricted to singlets.
fm.uncorrected_labels, fm.OUT = singlets, LONG
fm.run()
res['directed_all'], res['directed_singlets'] = directed(
    OUT / 'marker_enrichment_long.csv'
), directed(LONG)

res = res.round(2)
res.to_csv(OUT / 'Supp_doublet_check.csv')
print('\n' + res.to_string())
for m in ['label_change', 'directed']:
    print(
        f'largest difference in {m}: {(res[f"{m}_all"] - res[f"{m}_singlets"]).abs().max():.2f} percentage points'
    )
