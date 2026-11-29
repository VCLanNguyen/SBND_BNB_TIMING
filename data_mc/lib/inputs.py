"""Inputs of the data / MC comparison: paths, data entries (applied calibration + preselection variables), MC slices, true bucket b.

- `set_paths`: every input path (notebook Setup cell, from `config.py`); outputs under `OUT`
- Data entries, MC slices, calibration CSV rows, segment numbers and periods: `common/samples.py` (shared with the s² tune of `true_bucket/`), imported from there
- `true_bucket`: b per segment from the `true_bucket/` product `true_bucket_density.npz`; `true_bucket_variants`: b of its error variants (MC error band);
  `set_paths` checks that both come from one `true_bucket/errors.ipynb` run (`DENS_ID`)
"""
import os

import numpy as np

from common import samples

TRUE_BUCKET = None              # `true_bucket/` product `true_bucket_density.npz`
TRUE_BUCKET_VARIANTS = None     # `true_bucket/` product `true_bucket_variants.npz` (b of the error variants)
OUT = None                      # output folder (`set_paths`)
FIGURES = None                  # OUT/figures
DENS_ID = '_dens_id'            # key in both true bucket files: md5 of the density arrays (`true_bucket/errors.ipynb`)


def set_paths(ntuple, calib_csv, true_bucket, mc_tree, out, entries, true_bucket_variants=None):
    """Input paths (files on a POSIX path: local disk or a mounted Fermilab area; never written to), output folder `out` (`config.out('data_mc')`;
    creates `out/run1`, `out/run2`, `out/figures`) and entry cache folder `entries` (`config.out('entries')`); data and MC paths go to
    `common.samples`; `true_bucket` None: data and MC only (`true_bucket_variants` not used); with `true_bucket`, `true_bucket_variants` is required
    and must come from the same `errors.ipynb` run."""
    global TRUE_BUCKET, TRUE_BUCKET_VARIANTS, OUT, FIGURES
    OUT = os.path.abspath(out)
    samples.set_paths(ntuple, calib_csv, mc_tree, OUT, entries)
    if true_bucket and not true_bucket_variants:
        raise ValueError('true_bucket_variants is required with true_bucket -- set TRUE_BUCKET_VARIANTS in config.py')
    TRUE_BUCKET = samples.need(true_bucket, 'true bucket density') if true_bucket else None
    TRUE_BUCKET_VARIANTS = samples.need(true_bucket_variants, 'true bucket variants') if true_bucket else None
    if true_bucket:
        with np.load(TRUE_BUCKET) as a, np.load(TRUE_BUCKET_VARIANTS) as b:
            ok = DENS_ID in a.files and DENS_ID in b.files and str(a[DENS_ID]) == str(b[DENS_ID])
        if not ok:
            raise ValueError(f'{TRUE_BUCKET} and {TRUE_BUCKET_VARIANTS} are not from the same true_bucket/errors.ipynb run -- set both in config.py')
    FIGURES = f'{OUT}/figures'
    os.makedirs(FIGURES, exist_ok=True)


def true_bucket(run, seg):
    """b of the segment from `TRUE_BUCKET`: (tt [ns, from the mode], ff normalised to 1, P [ns])."""
    with np.load(TRUE_BUCKET) as z:
        return z[f'{run}|{seg}|tt'], z[f'{run}|{seg}|ff'], float(z[f'{run}|{seg}|P'])


def true_bucket_variants(run, seg):
    """b of the true bucket error variants of the segment (`true_bucket/errors.ipynb`, `TRUE_BUCKET_VARIANTS`), all on one grid tt (mode of the
    reference at 0): dict(tt, ref, var [variant, tt], var_group (error group per variant), boot [resample, tt], slc [time slice, tt], slc_frac)."""
    with np.load(TRUE_BUCKET_VARIANTS) as z:
        return {n: z[f'{run}|{seg}|{n}'] for n in ('tt', 'ref', 'var', 'var_group', 'boot', 'slc', 'slc_frac')}
