"""scAR 0.7.0 on a GPU for all datasets, with runtime and memory, and repeated runs on WBC.

Input and parameters are the same as in the main analysis: cells after quality control, ambient profile from the
raw matrix (setup_anndata), sparsity 1, 200 epochs, batch size 64. Loading the data is not part of the
runtime. Every run uses its own process, so that the memory is measured separately.

Additional runs on WBC, compared in compare_wbc_scar.py:
    wbc_rep2     same settings as wbc, shows the difference between two identical runs
    wbc_batch    batch mode of scAR with the cartridge as batch. scAR then estimates one ambient profile per
                 cartridge from its cells and ignores the profile from the raw matrix

Usage:   python run_all_scar.py [hgmm1k wbc ...]      (in gpu_test/, scAR environment)
Input:   raw matrices in gpu_test/data/<dataset>/, processed scAR files in BENCH_DATA
Output:  runtime_scar_gpu.csv, corrected counts of the WBC runs in scar_out/
"""

import csv
import ctypes
import os
import subprocess
import sys
import threading
import time
from datetime import datetime
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROCESSED = Path(os.environ.get('SCAR_PROCESSED', os.environ.get('BENCH_DATA', 'data')))
DEVICE = os.environ.get('SCAR_DEVICE', 'cuda')
OUTDIR = HERE / 'scar_out'
CSV = HERE / 'runtime_scar_gpu.csv'
# run: (folder, file prefix, raw matrix, prob, batch mode)
RUNS = {
    'hgmm1k': (
        'hgmm1k',
        'hgmm1k',
        'SC3_v3_NextGem_DI_Human_Mouse_1K_raw_feature_bc_matrix.h5',
        0.995,
        None,
    ),
    'hgmm5k': ('hgmm5k', 'hgmm5k', 'hgmm_5k_v3_raw_feature_bc_matrix.h5', 0.995, None),
    'hgmm6k': ('hgmm6k', 'hgmm6k', '5k_hgmm_v3_nextgem_raw_feature_bc_matrix.h5', 0.995, None),
    'hgmm10k': (
        'hgmm10k',
        'hgmm10k',
        '10k_hgmm_3p_gemx_Multiplex_count_raw_feature_bc_matrix.h5',
        0.995,
        None,
    ),
    'hgmm12k': ('hgmm12k', 'hgmm12k', '10k_hgmm_v3_nextgem_raw_feature_bc_matrix.h5', 0.995, None),
    'hgmm20k': (
        'hgmm20k',
        'hgmm20k',
        '20k_hgmm_3p_HT_nextgem_Chromium_X_raw_feature_bc_matrix.h5',
        0.995,
        None,
    ),
    'wbc': ('wbc', 'WBC', 'WBC_raw.h5ad', 0.95, None),
    'pbmc': (
        'pbmc',
        'PBMC',
        '60k_Human_TotalSeqB_hashing_3p_gem-x_Multiplex_count_raw_feature_bc_matrix.h5',
        0.995,
        None,
    ),
    'bd_pbmc': ('bd_pbmc', 'BD_PBMC', 'BD_PBMC_raw.h5ad', 0.995, None),
    'pfc': ('pfc', 'PFC', 'PFC_raw.h5ad', 0.995, None),
    'wbc_batch': ('wbc', 'WBC', 'WBC_raw.h5ad', 0.95, 'cells'),
    'wbc_rep2': ('wbc', 'WBC', 'WBC_raw.h5ad', 0.95, None),
}
# runs whose corrected counts are stored
SAVE = {'wbc', 'wbc_batch', 'wbc_rep2'}


def load_inputs(folder, name, raw_file, cartridge):
    """Raw counts of the cells after quality control, and the raw matrix."""
    import h5py
    import anndata as ad
    import pandas as pd
    import scanpy as sc

    try:
        from anndata.io import read_elem
    except ImportError:
        from anndata.experimental import read_elem
    with h5py.File(PROCESSED / folder / f'{name}_scar_processed.h5ad', 'r') as h:
        X = read_elem(h['layers/raw']).tocsr().astype('float32')
        obs = read_elem(h['obs'])
        var = read_elem(h['var'])[['feature_types']]
    adata = ad.AnnData(
        X=X, obs=obs[['Cartridge']] if cartridge else pd.DataFrame(index=obs.index), var=var
    )
    raw_path = HERE / 'data' / folder / raw_file
    raw = sc.read_h5ad(raw_path) if raw_file.endswith('.h5ad') else sc.read_10x_h5(raw_path)
    raw.var_names_make_unique()
    return adata, raw


def one(key):
    """One run in its own process."""
    import matplotlib

    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    import psutil
    import torch
    from scar import model, setup_anndata

    if np.dtype(int).itemsize < 8:
        sys.exit(
            'numpy < 2 uses 32-bit integers on Windows. Please run: pip install "numpy>=2,<2.4"'
        )
    folder, name, raw_file, prob, batch = RUNS[key]
    adata, raw = load_inputs(folder, name, raw_file, cartridge=batch is not None or key == 'wbc')
    print(
        f'{key}: {adata.n_obs} cells x {adata.n_vars} genes, {raw.n_obs} droplets in the raw matrix',
        flush=True,
    )

    proc, stop, peak = psutil.Process(os.getpid()), threading.Event(), [0.0]

    def monitor():
        """Track the peak memory every 2 s."""
        while not stop.is_set():
            peak[0] = max(peak[0], proc.memory_info().rss / 1e9)
            stop.wait(2)

    if DEVICE == 'cuda':
        torch.cuda.reset_peak_memory_stats()
    threading.Thread(target=monitor, daemon=True).start()
    # the runtime starts here
    t0 = time.time()
    setup_anndata(adata=adata, raw_adata=raw, prob=prob, kneeplot=True)
    plt.close('all')
    del raw
    amb = adata.uns['ambient_profile_Gene Expression']
    # make sure that the profile has the same gene order as the counts
    if not amb.index.equals(adata.var_names):
        print('Note: genes of the ambient profile were reordered', flush=True)
        amb = amb.reindex(adata.var_names).fillna(0)
    m = model(
        raw_count=adata,
        ambient_profile=amb,
        feature_type='mRNA',
        sparsity=1,
        device=DEVICE,
        batch_key='Cartridge' if batch else None,
    )
    m.train(epochs=200, batch_size=64, verbose=True)
    m.inference()
    # and ends here
    minutes = (time.time() - t0) / 60
    stop.set()

    corr = m.native_counts
    frac = 1 - corr.sum() / adata.X.sum()
    OUTDIR.mkdir(exist_ok=True)
    if key in SAVE:
        import anndata as ad

        out = ad.AnnData(
            X=corr.astype('float32'),
            obs=adata.obs[[c for c in ['Cartridge'] if c in adata.obs]],
            var=adata.var,
        )
        out.write_h5ad(OUTDIR / f'{key}_scar_gpu.h5ad', compression='gzip')
    row = {
        'run': key,
        'start': datetime.fromtimestamp(t0).isoformat(timespec='seconds'),
        'runtime_min': round(minutes, 1),
        'completed': True,
        'peak_ram_gb': round(peak[0], 2),
        'gpu_peak_memory_gb': (
            round(torch.cuda.max_memory_reserved() / 1e9, 2) if DEVICE == 'cuda' else ''
        ),
        'n_cells': adata.n_obs,
        'n_genes': adata.n_vars,
        'frac_counts_removed': round(float(frac), 4),
        'batch_mode': batch or '',
        'gpu': 'AMD Radeon RX 7800 XT (16 GB, ROCm 7.2.1)',
    }
    new = not CSV.exists()
    with open(CSV, 'a', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(row))
        if new:
            w.writeheader()
        w.writerow(row)
    print(
        f'{key}: done, {minutes:.1f} min, peak RAM {peak[0]:.1f} GB, {100 * frac:.1f}% removed',
        flush=True,
    )


def done():
    """Runs that are already finished."""
    if not CSV.exists():
        return set()
    with open(CSV) as f:
        return {r['run'] for r in csv.DictReader(f) if r['completed'] == 'True'}


if __name__ == '__main__':
    if len(sys.argv) == 3 and sys.argv[1] == '--one':
        one(sys.argv[2])
        sys.exit()
    if os.name == 'nt':
        # keep Windows from going to sleep during the run
        ctypes.windll.kernel32.SetThreadExecutionState(0x80000000 | 0x00000001)
    OUTDIR.mkdir(exist_ok=True)
    order = [
        'hgmm1k',
        'wbc',
        'wbc_batch',
        'hgmm6k',
        'hgmm5k',
        'hgmm20k',
        'hgmm12k',
        'hgmm10k',
        'pbmc',
        'bd_pbmc',
        'pfc',
        'wbc_rep2',
    ]
    todo = sys.argv[1:] or order
    for key in todo:
        if key in done():
            print(f'{key}: already done, skipped')
            continue
        print(f'{datetime.now():%Y-%m-%d %H:%M} {key}: started', flush=True)
        with open(OUTDIR / f'{key}_console.txt', 'w', encoding='utf-8') as con:
            rc = subprocess.run(
                [sys.executable, __file__, '--one', key], stdout=con, stderr=subprocess.STDOUT
            ).returncode
        last = (OUTDIR / f'{key}_console.txt').read_text(errors='ignore').strip().splitlines()[-1:]
        print(
            f'{datetime.now():%Y-%m-%d %H:%M} '
            + (last[0] if rc == 0 and last else f'{key}: ERROR (see scar_out/{key}_console.txt)'),
            flush=True,
        )
