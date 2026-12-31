"""Three runs of CellBender on WBC: main analysis (CPU), run_all_cellbender.py (GPU) and cellbender_fpr.py (GPU, seed 1).

Uses the cells of the main analysis after quality control and the same annotation as compare_wbc_scar.py.

Usage:   python compare_wbc_cellbender.py      (in gpu_test/, CellTypist needed)
Output:  wbc_eval/cellbender_runs.csv, wbc_eval/cellbender_pairwise.csv
"""

from itertools import combinations
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
import scanpy as sc
from compare_wbc_scar import DATA, OUT, N_SAMPLE, annotate, read_elem

HERE = Path(__file__).resolve().parent


def main():
    """Annotate all runs and compare them."""
    OUT.mkdir(exist_ok=True)
    with h5py.File(DATA / 'WBC_cellbender_processed.h5ad', 'r') as h:
        raw = read_elem(h['layers/raw']).tocsr().astype(np.float32)
        cpu = read_elem(h['layers/corr']).tocsr().astype(np.float32)
        cells = read_elem(h['obs']).index.astype(str)
        genes = read_elem(h['var']).index.astype(str)
    runs = {'raw': raw, 'CellBender CPU': cpu}
    for name, f in [
        ('CellBender GPU', HERE / 'data' / 'wbc' / 'WBC_cellbender.h5'),
        ('CellBender GPU, seed 1', HERE / 'cellbender_fpr' / 'wbc_seed1' / 'wbc_filtered.h5'),
    ]:
        gpu = sc.read_10x_h5(f)
        gpu.var_names_make_unique()
        ci, gi = gpu.obs_names.get_indexer(cells), gpu.var_names.get_indexer(genes)
        assert (ci >= 0).all() and (gi >= 0).all(), 'barcodes or genes do not match'
        runs[name] = gpu.X[ci][:, gi].tocsr().astype(np.float32)

    sample = np.random.default_rng(0).choice(len(cells), N_SAMPLE, replace=False)
    lab, rows, rows_out = {}, {}, []
    for name, X in runs.items():
        print(f'{name}: annotating ...', flush=True)
        lab[name] = annotate(X, genes, cells)
        rows[name] = (np.asarray(X.sum(1)).ravel(), np.log1p(X[sample].toarray()).ravel())
        rows_out.append(
            {
                'run': name,
                'net_removed_pct': 100 * (1 - X.sum() / raw.sum()),
                'added_pct_of_raw': 100 * np.clip((X - raw).data, 0, None).sum() / raw.sum(),
                'label_changed_vs_raw_pct': (
                    100 * (lab[name] != lab['raw']).mean() if name != 'raw' else 0
                ),
            }
        )
    pw = pd.DataFrame(
        [
            {
                'a': a,
                'b': b,
                'n_cells': len(cells),
                'r_cell_totals': np.corrcoef(rows[a][0], rows[b][0])[0, 1],
                'r_log1p_values_1000cells': np.corrcoef(rows[a][1], rows[b][1])[0, 1],
                'label_disagreement_pct': 100 * (lab[a] != lab[b]).mean(),
            }
            for a, b in combinations(list(runs)[1:], 2)
        ]
    ).round(4)
    table = pd.DataFrame(rows_out).round(3)
    table.to_csv(OUT / 'cellbender_runs.csv', index=False)
    pw.to_csv(OUT / 'cellbender_pairwise.csv', index=False)
    print('\n', table.to_string(index=False), '\n\n', pw.to_string(index=False))


if __name__ == '__main__':
    main()
