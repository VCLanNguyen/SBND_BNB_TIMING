"""Input / output paths (str, absolute) -- every file path goes through here; each notebook's Setup sets them from `config.py` (`set_paths`).

- Inputs: `STORE[run]` = folder of the stored raw RWM traces (one `run_<DAQ run>.npz` per DAQ run, `store_file`); `CALIB[run]` = calibration CSV of
  the run (`sbnd_fine_calibration.csv` from `calibration/`: time chunks, periods, segments); `TRACE_LIST[run]` = the traces of the extraction
  (`config.TRACE_LIST`, set by every notebook that reads traces; every reader of the store takes these keys only, `trace_list`)
- Outputs: `OUT` (`config.out('true_bucket')`): `OUT/run{1,2}/` = Step 1 trace fits, `OUT/` = extraction products (`out_file`, `products`)
- Stamps (`common.io` convention: removed before, written after what they describe; a reader raises on a mismatch):
  - Step 1 fits: `OUT/run{1,2}/trace_fits.json` (trace list md5, store files of the listed runs) → `read_fits`
  - Steps 2-5 caches of `true_bucket.ipynb` (`CACHES`): `CACHE_STAMP` (+ calibration CSVs, Step 1 fit md5s) → `check_cache_stamp`
  - Step 6 products of `errors.ipynb` (`ERRORS_PRODUCTS`): `ERRORS_STAMP` (md5 of the cache stamp, the s² tune inputs
    `common.bias_correction.tune_stamp`, the product md5s) → `check_errors_stamp` (readers pass the current `tune_stamp`)
"""
import json
import os
from types import SimpleNamespace

import pandas as pd

import ad_trace as at
from common.io import ERRORS_STAMP, clear_stamp, file_stamp, md5, stamp_matches, write_stamp


STORE = {1: None, 2: None}       # raw-trace store folder per run (`set_paths`)
CALIB = {1: None, 2: None}       # calibration CSV per run (`set_paths`)
TRACE_LIST = {1: None, 2: None}  # trace list per run (`set_paths`; the shipped lists: config.py default)
OUT = None                       # output folder (`set_paths`)


def set_paths(store=None, calib=None, out=None, trace_list=None, create_store=False):
    """`store` = {run: raw-trace store folder} (must exist; `create_store`: created if its parent folder exists, as `fetch_traces.ipynb`),
    `calib` = {run: calibration CSV}, `out` = output folder (`config.out('true_bucket')`; None: outputs not used), `trace_list` = {run: trace list
    CSV} (`config.TRACE_LIST`; None: not used); creates `out/run1`, `out/run2`."""
    global OUT
    for run, p in (calib or {}).items():
        if not p or not os.path.isfile(p):
            raise FileNotFoundError(f'Run {run} calibration CSV not found: {p!r} -- set CALIB_CSV in config.py')
        CALIB[run] = os.path.abspath(p)
    for run, p in (trace_list or {}).items():
        if not p or not os.path.isfile(p):
            raise FileNotFoundError(f'Run {run} trace list not found: {p!r} -- set TRACE_LIST in config.py')
        TRACE_LIST[run] = os.path.abspath(p)
    for run, p in (store or {}).items():
        if not p:
            raise FileNotFoundError(f'Run {run} trace store not set -- set AD_STORE in config.py')
        if create_store:
            if not os.path.isdir(os.path.dirname(os.path.abspath(p))):
                raise FileNotFoundError(f'Run {run} trace store: parent folder of {p!r} missing -- set AD_STORE in config.py')
            os.makedirs(p, exist_ok=True)
        elif not os.path.isdir(p):
            raise FileNotFoundError(f'Run {run} trace store not found: {p!r} -- set AD_STORE in config.py (true_bucket/README.md)')
        STORE[run] = os.path.abspath(p)
    if out:
        OUT = os.path.abspath(out)
        for run in (1, 2):
            os.makedirs(f'{OUT}/run{run}', exist_ok=True)


def trace_list(run):
    """Traces of the extraction for the run (`TRACE_LIST[run]`: run, event (−1 = time-sampled), ts_ns, status, fit_row (≥ 0: Step 1 fit order))."""
    if not TRACE_LIST[run]:
        raise ValueError(f'Run {run} trace list not set -- pass trace_list=config.TRACE_LIST to paths.set_paths')
    return pd.read_csv(TRACE_LIST[run])


def store_file(run, daq_run):
    """Store file of one DAQ run in the run's store (`ad_trace.store_path`)."""
    return at.store_path(STORE[run], daq_run)


def _store_stamp(run):
    # `file_stamp` of the store files of the listed DAQ runs (missing file: None)
    return [file_stamp(store_file(run, r)) if os.path.exists(store_file(run, r)) else None for r in sorted(trace_list(run)['run'].unique())]


def fits_csv(run):
    """Step 1 per-trace fits of the run (`trace_fits` notebook); read with `read_fits`."""
    return f'{OUT}/run{run}/trace_fits.csv'


def buckets_npz(run):
    """Step 1 per-bucket fit results of the run, rows = `fits_csv` rows."""
    return f'{OUT}/run{run}/trace_buckets.npz'


def _fits_stamp_path(run):
    return f'{OUT}/run{run}/trace_fits.json'


def _fits_stamp(run):
    return dict(trace_list_md5=md5(TRACE_LIST[run]), store=_store_stamp(run))


def clear_fits_stamp(run):
    """Remove the Step 1 stamp of the run (`trace_fits.ipynb`, before writing the fits)."""
    clear_stamp(_fits_stamp_path(run))


def write_fits_stamp(run):
    """Step 1 stamp of the run (trace list md5, store files of the listed runs); call after writing `fits_csv` and `buckets_npz`."""
    write_stamp(_fits_stamp_path(run), _fits_stamp(run))


def read_fits(run):
    """Step 1 per-trace fits of the run (`fits_csv`, `ts` parsed); raises if they were made from another trace list or store, or do not hold
    exactly the listed traces with `fit_row` ≥ 0, in that order."""
    if not stamp_matches(_fits_stamp_path(run), _fits_stamp(run)):
        raise RuntimeError(f'{fits_csv(run)}: Step 1 trace fits missing or made from another trace list / store -- rerun trace_fits.ipynb')
    f = pd.read_csv(fits_csv(run), parse_dates=['ts'])
    lst = trace_list(run)
    lst = lst[lst['fit_row'] >= 0].sort_values('fit_row')
    same = (len(f) == len(lst) and (f['run'].values == lst['run'].values).all() and (f['event'].values == lst['event'].values).all()
            and (f['ts'].values.astype('datetime64[ns]').astype('int64') == lst['ts_ns'].values).all())
    if not same:
        raise RuntimeError(f'{fits_csv(run)}: rows differ from the trace list {TRACE_LIST[run]} -- rerun trace_fits.ipynb')
    return f


PRODUCTS = dict(                                   # output files under OUT (`products`)
    TERM='ad_term.npz',                            # Step 2: end-of-spill probes per AD config
    TAILS='end_of_spill.npz',                      # Step 2: mean trace after the last bucket per AD config
    WB='corrected_histograms.npz',                 # Step 2: per-bucket histograms of the corrected traces per segment
    FITS='true_bucket_fits.pkl',                   # Steps 4-5: H, taps and group fits (b before s²)
    DENS='true_bucket_density.npz',                # Step 6: true bucket b per segment
    CSV='true_bucket.csv',                         # Step 6: values + errors per segment
    COV='true_bucket_cov.npz',                     # Step 6: cross-segment covariance of the errors
    VAR='true_bucket_variants.npz',                # Step 6: b of every error variant (MC error band of the Data/MC comparison)
    LOG='errors_progress.log')                     # progress of `errors.ipynb`


def products():
    """Output files (`PRODUCTS`) as attributes: `F = products()`, `F.DENS` = OUT/true_bucket_density.npz."""
    return SimpleNamespace(**{k: out_file(v) for k, v in PRODUCTS.items()})


def out_file(name):
    """`OUT/<name>`."""
    return f'{OUT}/{name}'


CACHES = ('TERM', 'TAILS', 'WB', 'FITS')            # `PRODUCTS` written by `true_bucket.ipynb`, read by `errors.ipynb` and `figures.ipynb`
CACHE_STAMP = 'true_bucket_inputs.json'            # their input stamp, in OUT
ERRORS_PRODUCTS = ('DENS', 'CSV', 'COV', 'VAR')    # `PRODUCTS` written by `errors.ipynb`, read by `results.ipynb`, `figures.ipynb` and `data_mc/`;
                                                   # their stamp: OUT/`common.io.ERRORS_STAMP` (data_mc/ reads its 'DENS' and 'VAR' md5s)


def _cache_stamp():
    F = products()
    return dict(calib_md5=[md5(CALIB[r]) for r in (1, 2)], trace_list_md5=[md5(TRACE_LIST[r]) for r in (1, 2)],
                store=[_store_stamp(r) for r in (1, 2)], trace_fits_md5=[md5(fits_csv(r)) for r in (1, 2)],
                caches={k: os.path.exists(getattr(F, k)) for k in CACHES})


def clear_cache_stamp():
    """Remove the `CACHES` stamp (`true_bucket.ipynb` Setup, before rewriting them) and the `errors.ipynb` stamp built on them."""
    clear_stamp(out_file(CACHE_STAMP))
    clear_stamp(out_file(ERRORS_STAMP))


def write_cache_stamp():
    """Input stamp of the `CACHES` (calibration CSV md5, trace lists, store files, Step 1 fit md5s) → `OUT/CACHE_STAMP`; call after writing them."""
    write_stamp(out_file(CACHE_STAMP), _cache_stamp())


def check_cache_stamp():
    """Raises if the `CACHES` are missing or were made from other inputs than the current ones (or the stamp is missing)."""
    if not stamp_matches(out_file(CACHE_STAMP), _cache_stamp()):
        raise RuntimeError(f'{out_file(CACHE_STAMP)}: true_bucket.ipynb caches missing or made from other inputs (calibration CSV, trace store, trace list '
                           'or trace fits changed) -- rerun trace_fits.ipynb / true_bucket.ipynb')


def _errors_stamp(tune):
    F = products()
    return dict(cache_stamp_md5=md5(out_file(CACHE_STAMP)), tune=tune, md5={k: md5(getattr(F, k)) for k in ERRORS_PRODUCTS})


def clear_errors_stamp():
    """Remove the `errors.ipynb` stamp (its Setup, before rewriting the `ERRORS_PRODUCTS`)."""
    clear_stamp(out_file(ERRORS_STAMP))


def write_errors_stamp(tune):
    """Stamp of the `ERRORS_PRODUCTS`: md5 of the cache stamp, `tune` = the inputs of the s² tune (`common.bias_correction.tune_stamp`:
    calibration CSVs, ntuples, MC ntuple, data bias correction), md5 of each product; call after writing all of them."""
    write_stamp(out_file(ERRORS_STAMP), _errors_stamp(tune))


def check_errors_stamp(tune):
    """Raises if the `ERRORS_PRODUCTS` are missing, were made from other caches than the current ones, one of them was rewritten since, or the s²
    tune used other inputs than `tune` (`common.bias_correction.tune_stamp()` of the current paths). The caches themselves: `check_cache_stamp`."""
    try:
        with open(out_file(ERRORS_STAMP)) as f:
            st = json.load(f)
        ok = (all(os.path.exists(getattr(products(), k)) for k in ERRORS_PRODUCTS) and os.path.exists(out_file(CACHE_STAMP))
              and stamp_matches(out_file(ERRORS_STAMP), _errors_stamp(st['tune'])))
    except (OSError, ValueError, KeyError):
        ok = False
    if not ok:
        raise RuntimeError(f'{out_file(ERRORS_STAMP)}: errors.ipynb products missing, partly rewritten, made from other caches or stamped in an '
                           'older format -- rerun errors.ipynb')
    if st['tune'] != json.loads(json.dumps(tune)):
        raise RuntimeError(f'{out_file(ERRORS_STAMP)}: errors.ipynb s² tune made from another calibration CSV, ntuple, MC ntuple or data bias '
                           'correction -- rerun errors.ipynb, then results.ipynb and figures.ipynb')
