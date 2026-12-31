"""CellBender 0.3.0 on a GPU for all datasets, with runtime and memory.

The parameters are the same as in the main analysis, which was run on CPUs. Datasets are processed one after the
other, and finished datasets are skipped. An unfinished run starts again from the beginning, so that
the runtime is measured correctly.

Usage:   python run_all_cellbender.py [hgmm6k wbc ...]      (in gpu_test/, CellBender environment)
Input:   raw matrices in gpu_test/data/<dataset>/
Output:  runtime_cellbender_gpu.csv and the CellBender output in the data folders
"""

import csv
import ctypes
import os
import re
import subprocess
import sys
import threading
import time
from datetime import datetime
from pathlib import Path
import psutil

HERE = Path(__file__).resolve().parent
OUT = HERE / 'runtime_cellbender_gpu.csv'
# folder, raw matrix, expected cells, total droplets
DATASETS = [
    ('hgmm1k', 'SC3_v3_NextGem_DI_Human_Mouse_1K_raw_feature_bc_matrix.h5', 2000, 10000),
    ('hgmm6k', '5k_hgmm_v3_nextgem_raw_feature_bc_matrix.h5', 6000, 25000),
    ('hgmm5k', 'hgmm_5k_v3_raw_feature_bc_matrix.h5', 5000, 30000),
    ('hgmm20k', '20k_hgmm_3p_HT_nextgem_Chromium_X_raw_feature_bc_matrix.h5', 15000, 50000),
    ('hgmm12k', '10k_hgmm_v3_nextgem_raw_feature_bc_matrix.h5', 12000, 30000),
    ('hgmm10k', '10k_hgmm_3p_gemx_Multiplex_count_raw_feature_bc_matrix.h5', 13000, 40000),
    ('wbc', 'WBC_raw.h5ad', 120000, 132000),
    (
        'pbmc',
        '60k_Human_TotalSeqB_hashing_3p_gem-x_Multiplex_count_raw_feature_bc_matrix.h5',
        50000,
        150000,
    ),
    ('bd_pbmc', 'BD_PBMC_raw.h5ad', 250000, 400000),
    ('pfc', 'PFC_raw.h5ad', 170000, 300000),
]
# names used in the output files
NAME = {'wbc': 'WBC', 'pbmc': 'PBMC', 'bd_pbmc': 'BD_PBMC', 'pfc': 'PFC'}


def peak_ram(proc, stop, res):
    """Track the memory of a process and its children every 10 s. The maximum (GB) is stored in res[0]."""
    while not stop.is_set():
        try:
            ps = [proc] + proc.children(recursive=True)
            res[0] = max(res[0], sum(p.memory_info().rss for p in ps if p.is_running()) / 1e9)
        except psutil.Error:
            pass
        stop.wait(10)


def run(folder, infile, n_exp, n_tot):
    """Run CellBender on one dataset and append runtime and memory to the table."""
    d = HERE / 'data' / folder
    name = NAME.get(folder, folder)
    log = d / f'{name}_cellbender.log'
    if log.exists() and 'Completed remove-background' in log.read_text(errors='ignore'):
        print(f'{folder}: already done, skipped')
        return
    # remove the checkpoint of an interrupted run
    for f in [d / 'ckpt.tar.gz', d / 'ckpt.tar.gz.tmp']:
        if f.exists():
            f.unlink()
    cmd = [
        sys.executable,
        str(HERE / 'cellbender_run.py'),
        'remove-background',
        '--cuda',
        '--input',
        infile,
        '--output',
        f'{name}_cellbender.h5',
        '--expected-cells',
        str(n_exp),
        '--total-droplets-included',
        str(n_tot),
        '--epochs',
        '150',
    ]
    print(f'{datetime.now():%Y-%m-%d %H:%M} {folder}: started', flush=True)
    t0, stop, ram = time.time(), threading.Event(), [0.0]
    with open(d / f'{name}_console.txt', 'w', encoding='utf-8') as con:
        p = subprocess.Popen(cmd, cwd=d, stdout=con, stderr=subprocess.STDOUT)
        mon = threading.Thread(
            target=peak_ram, args=(psutil.Process(p.pid), stop, ram), daemon=True
        )
        mon.start()
        rc = p.wait()
        stop.set()
        mon.join()
    minutes = (time.time() - t0) / 60
    txt_con = (d / f'{name}_console.txt').read_text(errors='ignore')
    txt_log = log.read_text(errors='ignore') if log.exists() else ''
    gpu = re.findall(r'GPU_PEAK_MEMORY_GB ([\d.]+)', txt_con)
    epoch = re.findall(r'\(([\d.]+) seconds per epoch\)', txt_log)
    ok = rc == 0 and 'Completed remove-background' in txt_log
    row = {
        'dataset': folder,
        'start': datetime.fromtimestamp(t0).isoformat(timespec='seconds'),
        'runtime_min': round(minutes, 1),
        'return_code': rc,
        'completed': ok,
        'peak_ram_gb': round(ram[0], 2),
        'gpu_peak_memory_gb': gpu[-1] if gpu else '',
        'seconds_per_epoch_first': epoch[0] if epoch else '',
        'gpu': 'AMD Radeon RX 7800 XT (16 GB, ROCm 7.2.1)',
    }
    new = not OUT.exists()
    with open(OUT, 'a', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(row))
        if new:
            w.writeheader()
        w.writerow(row)
    print(
        f'{datetime.now():%Y-%m-%d %H:%M} {folder}: {"done" if ok else "ERROR (see *_console.txt)"} '
        f'after {minutes:.0f} min, peak RAM {ram[0]:.1f} GB',
        flush=True,
    )
    if ok:
        # delete large files that are not needed
        for f in [d / 'ckpt.tar.gz', d / f'{name}_cellbender_posterior.h5']:
            if f.exists():
                f.unlink()


if __name__ == '__main__':
    if os.name == 'nt':
        # keep Windows from going to sleep during the run
        ctypes.windll.kernel32.SetThreadExecutionState(0x80000000 | 0x00000001)
    only = sys.argv[1:]
    for ds in DATASETS:
        if not only or ds[0] in only:
            run(*ds)
