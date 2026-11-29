"""Inputs of the data / MC comparison: paths, data entries (applied calibration + preselection variables), MC slices, true bucket b.

- `set_paths`: every input path (notebook Setup cell, from `config.py`); outputs under `OUT`
- Data entries, MC slices, calibration CSV rows, segment numbers and periods: `common/samples.py` (shared with the s² tune of `true_bucket/`), imported from there
- `true_bucket`: b per segment from the Sec. 7 output `true_bucket_density.npz`; `true_bucket_variants`: b of its error variants (MC error band)
"""
import os

import numpy as np

from common import samples

TRUE_BUCKET = None              # Sec. 7 output `true_bucket_density.npz`
TRUE_BUCKET_VARIANTS = None     # Sec. 7 output `true_bucket_variants.npz` (b of the error variants)
OUT = None                      # output folder (`set_paths`)
FIGURES = None                  # OUT/figures


def set_paths(ntuple, calib_csv, true_bucket, mc_tree, out, entries, true_bucket_variants=None):
    """Input paths (any readable path, local or Fermilab; never written to), output folder `out` (`config.out('data_mc')`; creates `out/run1`,
    `out/run2`, `out/figures`) and entry cache folder `entries` (`config.out('entries')`); data and MC paths go to `common.samples`; `true_bucket`
    None: data and MC only (`true_bucket_variants` not used); with `true_bucket`, `true_bucket_variants` is required."""
    global TRUE_BUCKET, TRUE_BUCKET_VARIANTS, OUT, FIGURES
    OUT = os.path.abspath(out)
    samples.set_paths(ntuple, calib_csv, mc_tree, OUT, entries)
    if true_bucket and not true_bucket_variants:
        raise ValueError('true_bucket_variants is required with true_bucket -- set TRUE_BUCKET_VARIANTS in config.py')
    TRUE_BUCKET = samples._need(true_bucket, 'true bucket density') if true_bucket else None
    TRUE_BUCKET_VARIANTS = samples._need(true_bucket_variants, 'true bucket variants') if true_bucket else None
    FIGURES = f'{OUT}/figures'
    os.makedirs(FIGURES, exist_ok=True)


def true_bucket(run, seg):
    """b of the segment from `TRUE_BUCKET`: (tt [ns, from the mode], ff normalised to 1, P [ns])."""
    with np.load(TRUE_BUCKET) as z:
        return z[f'{run}|{seg}|tt'], z[f'{run}|{seg}|ff'], float(z[f'{run}|{seg}|P'])


def true_bucket_variants(run, seg):
    """b of the true bucket error variants of the segment (Sec. 7 `errors.ipynb`, `TRUE_BUCKET_VARIANTS`), all on one grid tt (mode of the
    reference at 0): dict(tt, ref, var [variant, tt], var_group (error group per variant), boot [resample, tt], slc [time slice, tt], slc_frac)."""
    with np.load(TRUE_BUCKET_VARIANTS) as z:
        return {n: z[f'{run}|{seg}|{n}'] for n in ('tt', 'ref', 'var', 'var_group', 'boot', 'slc', 'slc_frac')}
