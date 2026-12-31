"""Supplementary tables on separate correction, differential expression and the CellBender parameter --fpr.

Formats the results of pfc_per_donor.py, scar_bd_per_sample.py, soupx_per_batch.py, de_analysis.py and cellbender_fpr.py. Nothing
is recalculated.

Usage:   python supp_tables_pooling_de.py
Output:  figure_3_data/Supp_pooling_table.csv
         figure_3_data/Supp_de_table_a.csv    all comparisons, pooled correction
         figure_3_data/Supp_de_table_b.csv    PFC, pooled and separate correction
         figure_3_data/Supp_cellbender_fpr_table.csv
"""

from pathlib import Path
import pandas as pd

D = Path('figure_3_data')
NAME = dict(
    uncorrected='Uncorrected',
    cellbender='CellBender',
    soupx='SoupX',
    decontx='DecontX',
    sccdc='scCDC',
    scar='scAR',
    cellclear='CellClear',
)
# one decimal place, and thousands separators
f1 = lambda s: s.map(lambda v: '' if pd.isna(v) else f'{v:.1f}')
num = lambda s: s.map(lambda v: f'{int(v):,}')


def pooling():
    """Table on pooled and separate correction."""
    p = pd.read_csv(D / 'Supp_pfc_per_donor.csv').assign(
        Dataset='PFC', n=lambda d: d.n_donors, dis=lambda d: d.label_disagreement_pct
    )
    b = (
        pd.read_csv(D / 'Supp_scar_bd_per_sample.csv')
        .query('sample == "all"')
        .assign(Dataset='PBMC (BD)', tool='scar', n=4, dis=float('nan'))
    )
    s = pd.read_csv(D / 'Supp_soupx_per_batch.csv').query('mode != "benchmark"')
    s = s.assign(
        Dataset=s.dataset.map({'wbc': 'WBC (BD)', 'bd_pbmc': 'PBMC (BD)'}),
        tool='soupx',
        n=s.n_batches,
        pct_added=0.0,
        dis=s.groupby('dataset').label_disagreement_vs_pooled_pct.transform('max'),
    )
    t = pd.concat([p, b, s[s.dataset == 'bd_pbmc'], s[s.dataset == 'wbc']], ignore_index=True)
    return pd.DataFrame(
        {
            'Dataset': t.Dataset,
            'Tool': t.tool.map(NAME),
            'Correction': t['mode'].map(lambda m: 'pooled' if m == 'pooled' else 'separate'),
            'Libraries': t.n.astype(int).astype(str),
            'Cells': num(t.n_cells),
            'Counts removed (%)': f1(t.pct_removed),
            'Counts added (%)': f1(t.pct_added),
            'Directed marker removal (%)': f1(t.directed_removal),
            'Labels changed (%)': f1(t.label_changed_pct),
            'Labels differing, pooled vs. separate (%)': f1(t.dis).replace('', '–'),
        }
    )


def fate(t, file):
    """How many genes that were significant in uncorrected data stayed significant.

    Counted separately for genes of other cell types (at least 10-fold higher there) and all remaining genes.
    """
    g = pd.read_csv(D / file)
    g = g[(g.FDR < 0.05) & (g.logFC.abs() >= 1) & g.foreign]
    out = []
    far = {k: set(x.gene) for k, x in g.groupby(['dataset', 'cell_type', 'tool'])}
    base = t[t.tool == 'uncorrected'].set_index(['dataset', 'cell_type']).de_genes
    for r in t.itertuples():
        u = far[r.dataset, r.cell_type, 'uncorrected']
        # remaining genes = all genes in the summary minus genes of other cell types
        k = len(u & far[r.dataset, r.cell_type, r.tool])
        n = base[r.dataset, r.cell_type]
        out.append([f'{k:,} / {len(u):,}', f'{n - r.lost - k:,} / {n - len(u):,}'])
    return pd.DataFrame(out, index=t.index)


def de(file):
    """Table on differential expression."""
    t = pd.read_csv(D / file)
    kept = fate(t, file.replace('summary.csv', 'genes.csv.gz'))
    unc = t.tool == 'uncorrected'
    blank = lambda s: s.where(~unc, '')
    mode = (
        ''
        if not t.tool.str.contains('per donor').any()
        else t.tool.map(
            lambda x: ', separate' if 'per donor' in x else '' if x == 'uncorrected' else ', pooled'
        )
    )
    return pd.DataFrame(
        {
            'Comparison': t.dataset.str.upper() + ', ' + t.cell_type,
            'Tool': t.tool.str.replace(' per donor', '').map(NAME) + mode,
            'DE genes': num(t.de_genes),
            'Kept (%)': blank(f1(t.kept_pct)),
            'Kept, other cell types': kept[0],
            'Kept, remaining': kept[1],
            'Lost / gained': blank(num(t.lost) + ' / ' + num(t.gained)),
            'Not supported': blank(num(t.unsupported)),
            'Reversed': blank(num(t.sign_flips)),
            'ρ': blank(t.rho_logFC.map('{:.3f}'.format)),
            'Counts left (%)': blank(f1(t.foreign_left_ref) + ' / ' + f1(t.foreign_left_test)),
        }
    )


def fpr():
    """Table on CellBender with other values of --fpr, without hgmm5k (invalid output on the GPU)."""
    d = pd.read_csv('figure2_data/Supp_cellbender_fpr.csv').query('run == "fpr test" and dataset != "hgmm5k"')
    cols = {'sensitivity': 'Sensitivity (%)', 'precision': 'Precision, extrapolated (%)', 'specificity': 'Specificity (%)',
            'pct_removed': 'Counts removed (%)', 'fold_deviation': 'Fold deviation'}
    d['Dataset'] = d.dataset.str.replace('hgmm', '')
    rows = d.set_index(['fpr', 'Dataset'])[list(cols)].map('{:.1f}'.format)
    g = d.groupby('fpr')[list(cols)]
    mean = g.mean().map('{:.1f}'.format) + ' ± ' + g.std().map('{:.1f}'.format)
    mean['Dataset'] = 'mean ± SD'
    t = pd.concat([rows.reset_index(), mean.reset_index()])
    t['Dataset'] = pd.Categorical(t.Dataset, ['6k', '10k', '12k', '20k', 'mean ± SD'])
    return t.sort_values(['fpr', 'Dataset']).rename(columns={'fpr': 'FPR', **cols})


if __name__ == '__main__':
    for name, t in [
        ('Supp_pooling_table', pooling()),
        ('Supp_de_table_a', de('Supp_de_summary.csv')),
        ('Supp_de_table_b', de('Supp_de_per_donor_summary.csv')),
        ('Supp_cellbender_fpr_table', fpr())
    ]:
        t.to_csv(D / f'{name}.csv', index=False)
        print(f'\n{name}\n' + t.to_string(index=False))
