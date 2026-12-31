"""Counts of marker genes inside and outside their cell type, before and after correction.

For every dataset, tool, cell type and marker gene, the script sums the raw, corrected, removed and
added counts, separately for cells of the type marked by the gene and for all other cells. Cell types are
the CellTypist labels of the uncorrected data. Only the marker columns are read from the .h5ad files,
so little memory is needed. Results are appended after every file, and a restart continues there.

Usage:
    python fig3_marker_enrichment.py --labels     # only list cell types and available markers
    python fig3_marker_enrichment.py              # full run with the Azimuth markers
    python fig3_marker_enrichment.py --markers markers_v1_cellmarker.csv --no-specific
                                                  # CellMarker genes used in the first version
Output:  figure_3_data/marker_enrichment_long.csv

If a marker belongs to several cell types, their names are separated by '|' (e.g. 'Monocytes|ILC').
"""

import os
import argparse
import time
from pathlib import Path
import h5py
import numpy as np
import pandas as pd

try:
    from anndata.io import read_elem
except ImportError:
    from anndata.experimental import read_elem

DATA = Path(os.environ.get('BENCH_DATA', 'data'))
OUT = Path('figure_3_data') / 'marker_enrichment_long.csv'
MARKERS = Path('markers_azimuth.csv')
TOOLS = ['cellbender', 'soupx', 'decontx', 'sccdc', 'scar', 'cellclear']
# folder: (file prefix, Azimuth reference, column with the cell labels)
DATASETS = {
    'pbmc': ('PBMC', 'human_pbmc', 'celltypist_predicted_label_coarse'),
    'wbc': ('WBC', 'human_pbmc', 'celltypist_predicted_label_coarse'),
    'bd_pbmc': ('BD_PBMC', 'human_pbmc', 'celltypist_predicted_label_coarse'),
    'pfc': ('PFC', 'human_motorcortex', 'celltypist_predicted_label'),
}
# rows read at once
CHUNK = 10_000
SPECIFIC = True

# CellTypist gives detailed labels for PFC such as "L2-3 CUX2 ..." or "InN SST ...".
# The first word defines the major cell type.
PFC_PREFIX = {
    'Oligo': 'Oligodendrocytes',
    'Astro': 'Astrocytes',
    'OPC': 'OPCs',
    'COP': 'COP',
    'InN': 'Inhibitory Interneurons',
    'Micro': 'Microglia',
    'Endo': 'Endothelial cells',
    'VLMC': 'VLMCs',
    'PC': 'Pericytes',
    'SMC': 'SMC',
    'Macro': 'Macrophages',
    'T': 'T cells',
    'B': 'B cells',
    'RB': 'Erythrocytes',
    'Myeloid': 'Myeloid',
}
# old and new symbols of the same gene
ALIAS = {
    'HIST1H2AC': 'H2AC6',
    'HRASLS2': 'PLAAT2',
    'ADGRL4': 'ELTD1',
    'ADGRV1': 'GPR98',
    'FAM19A1': 'TAFA1',
    'C10orf11': 'LRMDA',
    'MARCH1': 'MARCHF1',
    'FAM46A': 'TENT5A',
    'FYB': 'FYB1',
    'FYB1': 'FYB',
}


def to_coarse(ds, labels):
    """Map the detailed PFC labels to major cell types. Other datasets already use major types."""
    if ds != 'pfc':
        return labels
    first = pd.Series(labels).str.split(' ').str[0]
    return np.where(
        first.str.match(r'^L\d'), 'Excitatory neurons', first.map(PFC_PREFIX).fillna(first)
    ).astype(str)


def h5(ds, tool):
    """Path of the processed file of a dataset and tool."""
    return DATA / ds / f'{DATASETS[ds][0]}_{tool}_processed.h5ad'


def df_index(f, key):
    """Index of an obs or var table in an open .h5ad file."""
    g = f[key]
    return pd.Index(np.asarray(read_elem(g[g.attrs['_index']]), dtype=str))


def read_cols(g, idx):
    """Read the columns idx (sorted) of a sparse or dense matrix as a dense array."""
    if isinstance(g, h5py.Dataset):
        return g[:, idx].astype(np.float32)
    enc = g.attrs['encoding-type']
    enc = enc.decode() if isinstance(enc, bytes) else enc
    n_rows, n_cols = g.attrs['shape']
    ip = g['indptr'][:]
    out = np.zeros((n_rows, len(idx)), np.float32)
    if enc == 'csc_matrix':
        for k, j in enumerate(idx):
            s, e = ip[j], ip[j + 1]
            out[g['indices'][s:e], k] = g['data'][s:e]
        return out
    pos = np.full(n_cols, -1, np.int64)
    pos[idx] = np.arange(len(idx))
    for r0 in range(0, n_rows, CHUNK):
        r1 = min(r0 + CHUNK, n_rows)
        s, e = ip[r0], ip[r1]
        ind = g['indices'][s:e]
        keep = pos[ind] >= 0
        if keep.any():
            rows = np.repeat(np.arange(r0, r1), np.diff(ip[r0 : r1 + 1]))[keep]
            out[rows, pos[ind[keep]]] = g['data'][s:e][keep]
    return out


def marker_table(ref, var_names, groups_present, specific=True):
    """Markers of a reference that are present in the data.

    Returns the table of cell types and genes, and the markers that were not found. With specific=True,
    genes that mark more than one cell type are left out.
    """
    m = pd.read_csv(MARKERS)
    m = m[(m.reference == ref) & (m.group != '-')].copy()
    vn = set(var_names)
    m['gene_data'] = [
        next((c for c in (g, g.replace('.', '-'), ALIAS.get(g)) if c in vn), None) for g in m.gene
    ]
    missing = sorted(set(m.gene[m.gene_data.isna()]))
    m = m.dropna(subset=['gene_data'])
    m = m[m.group.map(lambda g: any(x in groups_present for x in g.split('|')))]
    m = m.drop_duplicates(['group', 'gene_data'])
    if specific:
        shared = m.groupby('gene_data').group.nunique()
        # keep genes that mark a single cell type
        m = m[m.gene_data.map(shared) == 1]
    return m[['group', 'gene_data']].rename(columns={'gene_data': 'gene'}), missing


def uncorrected_labels(ds):
    """Cell type of every cell in the uncorrected data, and the gene names."""
    with h5py.File(h5(ds, 'uncorrected'), 'r') as f:
        names = df_index(f, 'obs')
        lab = np.asarray(read_elem(f['obs'][DATASETS[ds][2]]), dtype=str)
        var = df_index(f, 'var')
    return pd.Series(to_coarse(ds, lab), index=names), var


def check_labels():
    """Print the number of cells per type and whether markers exist for it."""
    for ds, (_, ref, col) in DATASETS.items():
        lab, var = uncorrected_labels(ds)
        m = pd.read_csv(MARKERS)
        groups = {x for g in m.group[(m.reference == ref) & (m.group != '-')] for x in g.split('|')}
        vc = lab.value_counts()
        print(f'\n=== {ds} ({col}), {len(lab):,} cells')
        for l, n in vc.items():
            print(f'  {l:<30} {n:>8,}  {"has markers" if l in groups else "-- no markers"}')
        mk, missing = marker_table(ref, var, set(vc.index[vc >= 50]), SPECIFIC)
        print(f'  -> {len(mk)} markers in {mk.group.nunique()} cell types, not found: {missing}')


def run():
    """Compute the marker counts for all datasets and tools."""
    OUT.parent.mkdir(exist_ok=True)
    done = set()
    if OUT.exists():
        d = pd.read_csv(OUT, usecols=['dataset', 'tool'])
        done = set(zip(d.dataset, d.tool))
    for ds, (_, ref, _) in DATASETS.items():
        lab, var = uncorrected_labels(ds)
        vc = lab.value_counts()
        mk, _ = marker_table(ref, var, set(vc.index[vc >= 50]), SPECIFIC)
        genes = sorted(set(mk.gene))
        for tool in TOOLS:
            p = h5(ds, tool)
            if (ds, tool) in done or not p.exists():
                continue
            t0 = time.time()
            with h5py.File(p, 'r') as f:
                names, v = df_index(f, 'obs'), df_index(f, 'var')
                gidx = v.get_indexer(genes)
                gidx = np.sort(gidx[gidx >= 0])
                gsel = v[gidx]
                if len(gsel) < len(genes):
                    print(f'  Note: {len(genes) - len(gsel)} markers are missing in {p.name}')
                raw = read_cols(f['layers/raw'], gidx)
                corr = read_cols(f['layers/corr'], gidx)
            shared = names.isin(lab.index)
            raw, corr, cell_lab = raw[shared], corr[shared], lab.reindex(names[shared]).values
            rem, add = np.clip(raw - corr, 0, None), np.clip(corr - raw, 0, None)
            col = {g: i for i, g in enumerate(gsel)}
            rows = []
            for grp, gene in mk.itertuples(index=False):
                if gene not in col:
                    continue
                j, inn = col[gene], np.isin(cell_lab, grp.split('|'))
                for side, msk in [('in', inn), ('out', ~inn)]:
                    rows.append(
                        {
                            'dataset': ds,
                            'tool': tool,
                            'group': grp,
                            'gene': gene,
                            'side': side,
                            'n_cells': int(msk.sum()),
                            'n_detected_raw': int((raw[msk, j] > 0).sum()),
                            'raw': float(raw[msk, j].sum()),
                            'corr': float(corr[msk, j].sum()),
                            'removed': float(rem[msk, j].sum()),
                            'added': float(add[msk, j].sum()),
                        }
                    )
            pd.DataFrame(rows).assign(n_shared=int(shared.sum()), n_file=len(names)).to_csv(
                OUT, mode='a', header=not OUT.exists(), index=False
            )
            print(
                f'{ds:<8} {tool:<11} {len(genes):>4} genes  {shared.sum():>8,} cells  {time.time() - t0:6.0f} s',
                flush=True,
            )
            del raw, corr, rem, add


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--labels', action='store_true', help='only show labels and available markers')
    ap.add_argument('--markers', default='markers_azimuth.csv', help='marker table')
    ap.add_argument(
        '--no-specific', action='store_true', help='keep genes that mark several cell types'
    )
    a = ap.parse_args()
    MARKERS, SPECIFIC = Path(a.markers), not a.no_specific
    if MARKERS.name != 'markers_azimuth.csv':
        OUT = OUT.with_name(f'marker_enrichment_{MARKERS.stem.replace("markers_", "")}_long.csv')
    if a.labels:
        check_labels()
    else:
        run()
