"""Input / output paths (str, absolute) -- every file path goes through here; each notebook's Setup sets them from `config.py` (`set_paths`).

- Inputs: `STORE[run]` = folder of the stored raw RWM traces (one `run_<DAQ run>.npz` per DAQ run); `CALIB[run]` = calibration CSV of the run
  (`sbnd_fine_calibration.csv` from `calibration/`: time chunks, periods, segments); `INPUTS` = small inputs shipped with the repo, `trace_list` = the
  traces of the extraction (every reader of the store takes these keys only)
- Outputs: `OUT` (`config.out('true_bucket')`): `OUT/run{1,2}/` = Step 1 trace fits, `OUT/` = extraction products (`out_file`, `products`)
- Step 2-5 caches of `true_bucket.ipynb` (`CACHES`): input stamp `write_cache_stamp` (written after them), checked by `check_cache_stamp` before they are read
- CSV output: `write_csv(df, path)` (`common/io.py`): one timestamp format everywhere
"""
import os
from pathlib import Path

import pandas as pd

from common.io import md5, stamp_matches, write_csv, write_stamp  # noqa: F401  (paths.write_csv in the notebooks)

ROOT = str(Path(__file__).resolve().parents[1])
INPUTS = f'{ROOT}/inputs'

STORE = {1: None, 2: None}       # raw-trace store folder per run (`set_paths`)
CALIB = {1: None, 2: None}       # calibration CSV per run (`set_paths`)
OUT = None                       # output folder (`set_paths`)


def set_paths(store=None, calib=None, out=None):
    """`store` = {run: raw-trace store folder}, `calib` = {run: calibration CSV}, `out` = output folder (`config.out('true_bucket')`; None: outputs
    not used, as `fetch_traces.ipynb`); checks that the calibration CSVs exist, creates `out/run1`, `out/run2` (and the store folders, so a fetch can fill them)."""
    global OUT
    for run, p in (calib or {}).items():
        if not p or not os.path.isfile(p):
            raise FileNotFoundError(f'Run {run} calibration CSV not found: {p!r} -- set CALIB_CSV in config.py')
        CALIB[run] = os.path.abspath(p)
    for run, p in (store or {}).items():
        if not p:
            raise FileNotFoundError(f'Run {run} trace store not set -- set AD_STORE in config.py')
        STORE[run] = os.path.abspath(p)
        os.makedirs(STORE[run], exist_ok=True)
    if out:
        OUT = os.path.abspath(out)
        for run in (1, 2):
            os.makedirs(f'{OUT}/run{run}', exist_ok=True)


def trace_list(run):
    """Traces of the extraction for the run (`INPUTS/traces_run<run>.csv`: run, event (−1 = time-sampled), ts_ns, status, fit_row (≥ 0: Step 1 fit order))."""
    return pd.read_csv(f'{INPUTS}/traces_run{run}.csv')


def fits_csv(run):
    """Step 1 per-trace fits of the run (`trace_fits` notebook)."""
    return f'{OUT}/run{run}/trace_fits.csv'


def buckets_npz(run):
    """Step 1 per-bucket fit results of the run, rows = `fits_csv` rows."""
    return f'{OUT}/run{run}/trace_buckets.npz'


PRODUCTS = dict(                                   # output files under OUT (`products`)
    TERM='ad_term.npz',                            # Step 2: end-of-spill probes per AD config
    TAILS='end_of_spill.npz',                      # Step 2: mean trace after the last bucket per AD config
    WB='corrected_histograms.npz',                 # Step 2: per-bucket histograms of the corrected traces per segment
    FITS='true_bucket_fits.pkl',                   # Steps 4-5: H, taps and group fits (b before s²)
    DENS='true_bucket_density.npz',                # Step 6: true bucket b per segment
    CSV='true_bucket.csv',                         # Step 6: values + errors per segment
    COV='true_bucket_cov.npz',                     # Step 6: cross-segment covariance of the errors
    VAR='true_bucket_variants.npz',                # Step 6: b of every error variant (Sec. 8 MC error band)
    LOG='errors_progress.log')                     # progress of `errors.ipynb`


def products():
    """Output files (`PRODUCTS`) as attributes: `F = products()`, `F.DENS` = OUT/true_bucket_density.npz."""
    from types import SimpleNamespace
    return SimpleNamespace(**{k: out_file(v) for k, v in PRODUCTS.items()})


def out_file(name):
    """`OUT/<name>`."""
    return f'{OUT}/{name}'


CACHES = ('TERM', 'TAILS', 'WB', 'FITS')            # `PRODUCTS` written by `true_bucket.ipynb`, read by `errors.ipynb` and `figures.ipynb`
CACHE_STAMP = 'true_bucket_inputs.json'            # their input stamp, in OUT


def _cache_stamp():
    return dict(calib_md5=[md5(CALIB[r]) for r in (1, 2)], store=[STORE[r] for r in (1, 2)],
                store_files=[len([f for f in os.listdir(STORE[r]) if f.endswith('.npz')]) for r in (1, 2)],
                trace_list_md5=[md5(f'{INPUTS}/traces_run{r}.csv') for r in (1, 2)], trace_fits_md5=[md5(fits_csv(r)) for r in (1, 2)])


def write_cache_stamp():
    """Input stamp of the `CACHES` (calibration CSV md5, trace stores, trace list and Step 1 fit md5s) → `OUT/CACHE_STAMP`; call after writing them."""
    write_stamp(out_file(CACHE_STAMP), _cache_stamp())


def check_cache_stamp():
    """Raises if the `CACHES` were made from other inputs than the current ones (or the stamp is missing)."""
    if not stamp_matches(out_file(CACHE_STAMP), _cache_stamp()):
        raise RuntimeError(f'{out_file(CACHE_STAMP)}: true_bucket.ipynb caches missing or made from other inputs (calibration CSV, trace store or '
                           'trace fits changed) -- rerun trace_fits.ipynb / true_bucket.ipynb')
