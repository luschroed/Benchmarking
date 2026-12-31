"""Start CellBender 0.3.0 with a recent version of PyTorch (tested with 2.9.1).

Pyro attaches a weak reference ("unconstrained") to every model parameter. Recent PyTorch versions try to
save it with the parameter, which fails, so that CellBender cannot write its checkpoint and stops. This script
removes the references while the checkpoint is saved and restores them afterwards. The model and
the inference are not changed.

Use it like the cellbender command:
    python cellbender_run.py remove-background --cuda --input raw.h5 --output out.h5 ...
"""

import os
import sys

# allow CellBender to load its own checkpoints (PyTorch 2.6 and later)
os.environ.setdefault('TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD', '1')

import numpy as np

# With numpy < 2, integers have 32 bits on Windows. The indices of CellBender (barcodes x genes) exceed this
# range without an error message.
if np.dtype(int).itemsize < 8:
    sys.exit(
        f'numpy {np.__version__}: integers have 32 bits. Please run: pip install "numpy>=2,<2.4"'
    )

import torch
import cellbender.remove_background.checkpoint as ck

_save = torch.save


def _params(obj, seen, depth=0):
    """All tensors in an object, including those in dictionaries and in the Pyro optimizer."""
    if id(obj) in seen or depth > 6:
        return
    seen.add(id(obj))
    if isinstance(obj, torch.Tensor):
        yield obj
    elif isinstance(obj, torch.nn.Module):
        yield from obj.parameters()
        yield from (q for v in vars(obj).values() for q in _params(v, seen, depth + 1))
    elif isinstance(obj, dict):
        yield from (q for kv in obj.items() for v in kv for q in _params(v, seen, depth + 1))
    elif isinstance(obj, (list, tuple)):
        yield from (q for v in obj for q in _params(v, seen, depth + 1))
    elif hasattr(obj, '__dict__') and not isinstance(obj, type):
        yield from (q for v in vars(obj).values() for q in _params(v, seen, depth + 1))


def _save_without_weakrefs(obj, f, *args, **kwargs):
    """torch.save without the weak references."""
    stash = []
    for p in _params(obj, set()):
        if 'unconstrained' in vars(p):
            stash.append((p, vars(p).pop('unconstrained')))
    try:
        return _save(obj, f, *args, **kwargs)
    finally:
        for p, ref in stash:
            p.unconstrained = ref


ck.torch.save = _save_without_weakrefs

# On Windows, os.rename does not overwrite existing files, but CellBender relies on this.
os.rename = os.replace

# CellBender would continue from an existing checkpoint, and the measured runtime would be wrong.
if os.path.exists('ckpt.tar.gz') and '--checkpoint' not in sys.argv:
    sys.exit(
        'ckpt.tar.gz already exists and CellBender would continue from it. Please delete it or use an empty folder.'
    )

import atexit


@atexit.register
def _gpu_peak():
    """Print the peak GPU memory, which is read by run_all_cellbender.py."""
    if torch.cuda.is_available():
        print(f'GPU_PEAK_MEMORY_GB {torch.cuda.max_memory_reserved() / 1e9:.2f}', flush=True)


from cellbender.base_cli import main

sys.argv = ['cellbender'] + sys.argv[1:]
main()
