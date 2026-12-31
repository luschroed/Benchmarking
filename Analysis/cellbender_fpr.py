"""CellBender with other values of --fpr and with other random seeds on the human-mouse mixtures.

Every dataset is trained once, and CellBender writes one output for each value of --fpr. The default of 0.01
was used in the main analysis. On hgmm5k, CellBender is also run with three other seeds, and on WBC with one
other seed (compared in gpu_test/compare_wbc_cellbender.py).

On our GPU machine (Windows, PyTorch 2.9.1 with ROCm 7.2.1), CellBender 0.3.0 produced invalid noise targets for
hgmm5k ("overflow encountered in cast" in console.txt). The output did not depend on --fpr or the seed and removed
too few counts. hgmm5k is therefore left out of Supplementary Table 13. No other dataset was affected.

Usage:
    python cellbender_fpr.py run      # CellBender environment, GPU, about 9 h
    python cellbender_fpr.py seeds    # CellBender environment, GPU, about 7 h; WBC needs about 60 GB of RAM
    python cellbender_fpr.py eval     # metrics as in Table 2
Output:  figure2_data/Supp_cellbender_fpr.csv

The output also lists the GPU run from gpu_test/run_all_cellbender.py ("earlier GPU run") and the
sensitivity of the main analysis (CPU, column sensitivity_benchmark). Finished datasets are skipped.
"""

import subprocess
import sys
import time
from pathlib import Path

FPR = ['0.0', '0.01', '0.05', '0.1']
GPU = Path(__file__).resolve().parent / 'gpu_test'
WORK = GPU / 'cellbender_fpr'
ORDER = ['hgmm5k', 'hgmm6k', 'hgmm12k', 'hgmm10k', 'hgmm20k']


SEEDS = [1, 2, 3]
# CellBender has no option for the seed (1234 is fixed in its code), so it is changed before the start.
SEED_CODE = """
import runpy, sys
sys.path.insert(0, sys.argv[1])
import cellbender.remove_background.consts as consts
consts.RANDOM_SEED = int(sys.argv[2])
script = sys.argv[1] + "/cellbender_run.py"
sys.argv = [script] + sys.argv[3:]
runpy.run_path(script, run_name="__main__")
"""


def out(ds, fpr):
    """Output of CellBender for a dataset and a value of --fpr."""
    return WORK / ds / f'{ds}_FPR_{fpr}_filtered.h5'


def out_seed(s):
    """Output of CellBender for hgmm5k and a seed."""
    return WORK / f'hgmm5k_seed{s}' / 'hgmm5k_filtered.h5'


def done(files):
    """True if all files exist and CellBender finished."""
    return all(f.exists() for f in files) and 'Completed remove-background' in (
        files[0].parent / f'{files[0].name.split("_")[0]}.log'
    ).read_text(errors='ignore')


def cellbender(ds, d, files, extra=(), seed=None):
    """Run CellBender in the folder d with the parameters of the main analysis and keep only the filtered output."""
    from run_all_cellbender import DATASETS

    if done(files):
        print(d.name, 'already done')
        return
    _, infile, n_exp, n_tot = next(x for x in DATASETS if x[0] == ds)
    d.mkdir(parents=True, exist_ok=True)
    # remove the checkpoint of an interrupted run
    for f in d.glob('ckpt.tar.gz*'):
        f.unlink()
    script = (
        [str(GPU / 'cellbender_run.py')] if seed is None else ['-c', SEED_CODE, str(GPU), str(seed)]
    )
    t = time.time()
    print(f'{time.strftime("%Y-%m-%d %H:%M")} {d.name}: started', flush=True)
    with open(d / 'console.txt', 'w', encoding='utf-8') as con:
        rc = subprocess.run(
            [
                sys.executable,
                *script,
                'remove-background',
                '--cuda',
                '--input',
                str(GPU / 'data' / ds / infile),
                '--output',
                f'{ds}.h5',
                '--expected-cells',
                str(n_exp),
                '--total-droplets-included',
                str(n_tot),
                '--epochs',
                '150',
                *extra,
            ],
            cwd=d,
            stdout=con,
            stderr=subprocess.STDOUT,
        ).returncode
    ok = rc == 0 and done(files)
    print(
        f'   {"done" if ok else "ERROR, see " + str(d / "console.txt")} after {(time.time() - t) / 60:.0f} min',
        flush=True,
    )
    if ok:
        for f in [
            d / 'ckpt.tar.gz',
            *(x for x in d.glob('*.h5') if not x.name.endswith('_filtered.h5')),
        ]:
            f.unlink(missing_ok=True)


def prepare():
    """Settings for long runs."""
    import ctypes

    sys.path.insert(0, str(GPU))
    if hasattr(ctypes, 'windll'):
        # keep Windows from going to sleep during the run
        ctypes.windll.kernel32.SetThreadExecutionState(0x80000000 | 0x00000001)


def run():
    """One run per dataset with all values of --fpr."""
    prepare()
    for ds in ORDER:
        cellbender(ds, WORK / ds, [out(ds, f) for f in FPR], ['--fpr', *FPR])


def run_seeds():
    """hgmm5k with other seeds."""
    prepare()
    for s in SEEDS:
        cellbender('hgmm5k', WORK / f'hgmm5k_seed{s}', [out_seed(s)], seed=s)
    cellbender('wbc', WORK / 'wbc_seed1', [WORK / 'wbc_seed1' / 'wbc_filtered.h5'], seed=1)


def evaluate():
    """Sensitivity, precision and specificity of all runs."""
    import h5py
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp
    from decontx_no_background import FILES, fetch, load_cells, metrics

    rows = []
    for ds in ORDER:
        if not any(out(ds, f).exists() for f in FPR):
            print(ds, 'not available yet')
            continue
        k = ds[4:]
        f_cells, _, mt_max, pct = FILES[k]
        a, species, human, mouse = load_cells(fetch(f_cells, GPU / 'data'), mt_max, pct)
        ref = (
            pd.read_csv(f'figure2_data/hgmm{k}_data.csv')
            .set_index('Tool')
            .loc['CellBender', 'pct removed true ambient']
        )
        runs = {('fpr test', x): out(ds, x) for x in FPR} | {
            ('earlier GPU run', '0.01'): GPU / 'data' / ds / f'{ds}_cellbender_filtered.h5'
        }
        if ds == 'hgmm5k':
            runs |= {(f'seed {s}', '0.01'): out_seed(s) for s in SEEDS}
        for (run_, fpr), file in runs.items():
            if not file.exists():
                continue
            with h5py.File(file, 'r') as h:
                g = h['matrix']
                bc = pd.Index(g['barcodes'].asstr()[:])
                C = sp.csr_matrix(
                    (g['data'][:].astype(float), g['indices'][:], g['indptr'][:]),
                    shape=(len(bc), a.n_vars),
                )
                assert (
                    g['features/id'].asstr()[:] == a.var.gene_ids.to_numpy()
                ).all(), 'genes do not match'
            m = np.asarray(a.obs_names.isin(bc))
            corr = C[bc.get_indexer(a.obs_names[m])]
            rows.append(
                dict(
                    dataset=ds,
                    run=run_,
                    fpr=float(fpr),
                    **metrics(a.X[m], corr, species[m], human, mouse),
                    sensitivity_benchmark=ref,
                )
            )
        print(
            pd.DataFrame([r for r in rows if r['dataset'] == ds])[
                [
                    'dataset',
                    'run',
                    'fpr',
                    'sensitivity',
                    'sensitivity_benchmark',
                    'precision',
                    'specificity',
                    'pct_removed',
                    'fold_deviation',
                ]
            ]
            .round(2)
            .to_string(index=False),
            flush=True,
        )
    if not rows:
        return
    d = pd.DataFrame(rows).round(3)
    d.to_csv('figure2_data/Supp_cellbender_fpr.csv', index=False)
    d = d[d.run == 'fpr test']
    print(
        f'\nMean ± SD of {d.dataset.nunique()} datasets\n',
        d.groupby('fpr')[
            ['sensitivity', 'precision', 'specificity', 'pct_removed', 'fold_deviation']
        ]
        .agg(['mean', 'std'])
        .round(2)
        .T.to_string(),
    )


if __name__ == '__main__':
    step = sys.argv[1] if len(sys.argv) > 1 else ''
    if step == 'run':
        run()
    elif step == 'seeds':
        run_seeds()
    elif step == 'eval':
        evaluate()
    else:
        sys.exit(__doc__)
