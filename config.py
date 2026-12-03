"""Input paths of SBND_BNB_TIMING -- the only file to edit before running the notebooks (README: Quick start).

- External inputs: data ntuples, MC ntuple, raw RWM trace stores (Fermilab copies listed in the section READMEs with their md5); relative
  paths are taken from the repo root
- Products of earlier sections: by default read from this repo's output (run the notebooks in the README order: `data_mc/bias_correction` runs
  before `true_bucket/errors`); to run a later section alone, point `CALIB_CSV` / `TRUE_BUCKET` / `TRUE_BUCKET_VARIANTS` to the shipped copies
  (section READMEs)
- Every notebook Setup calls `show(...)`: prints each path it uses and warns when a product's md5 differs from the shipped one; the producing
  notebooks also warn when they write a product somewhere else than where the later notebooks read it (`check_md5`)
"""
import os
import sys

from common.io import md5

ROOT = os.path.dirname(os.path.abspath(__file__))
PYTHON = (3, 10)                                           # Python of the tech note results (requirements.txt)

# ===== Set these paths =====
DATA_NTUPLE = {1: '/path/to/run1_timing_calib_ntuple.root',  # data ntuples (TimingCalibAna module)
               2: '/path/to/run2_timing_calib_ntuple.root'}
MC_NTUPLE = '/path/to/mc_timing_calib_ntuple.root'          # MC ntuple (TimingCalibAna module)
AD_STORE = {1: '/path/to/run1_rwm_traces',                 # raw RWM trace stores: folders of run_<DAQ run>.npz (untarred)
            2: '/path/to/run2_rwm_traces'}
OUT_DIR = f'{ROOT}/output'                                 # every notebook writes here: OUT_DIR/{calibration,true_bucket,data_mc,entries}

# ===== Products of earlier sections (default: this repo's output) =====
CALIB_CSV = {run: f'{OUT_DIR}/calibration/run{run}/sbnd_fine_calibration.csv' for run in (1, 2)}   # calibration/ → true_bucket/, data_mc/
TRUE_BUCKET = f'{OUT_DIR}/true_bucket/true_bucket_density.npz'                                      # true_bucket/ → data_mc/
TRUE_BUCKET_VARIANTS = f'{OUT_DIR}/true_bucket/true_bucket_variants.npz'                           # true_bucket/ → data_mc/ (MC error band from b)
BIAS_CORRECTION = {s: f'{OUT_DIR}/data_mc/bias_correction/{s}_bias_correction.csv' for s in ('data', 'mc')}   # data_mc/ output, md5 vs the shipped copies

# ===== Traces of the true bucket extraction (default: the shipped lists; a new trace store needs its own, true_bucket/README.md) =====
TRACE_LIST = {run: f'{ROOT}/true_bucket/inputs/traces_run{run}.csv' for run in (1, 2)}

# md5 of the shipped products (tech note results); a different md5 = a different calibration / true bucket than the tech note
SHIPPED_MD5 = {'CALIB_CSV 1': 'c42556d92c6baea1ea59a46df497f40d', 'CALIB_CSV 2': '75c0cc15267aa93b04d6131e8348c88c',
               'TRUE_BUCKET': 'fbf078ee58ed2ad518e5256e15c1cf6f', 'TRUE_BUCKET_VARIANTS': '3393b07429ebc55424cfd270b344e28c',
               'BIAS_CORRECTION data': '411e3dc4ac16885c093cb3b846f2b9f9', 'BIAS_CORRECTION mc': '54dbaa37909a18f4a9effe0060ff5184'}

# ===== below: no settings =====
_abs = lambda p: os.path.normpath(os.path.join(ROOT, p)) if isinstance(p, str) else p
DATA_NTUPLE, AD_STORE, CALIB_CSV, TRACE_LIST, BIAS_CORRECTION = ({k: _abs(v) for k, v in d.items()}
                                                                 for d in (DATA_NTUPLE, AD_STORE, CALIB_CSV, TRACE_LIST, BIAS_CORRECTION))
MC_NTUPLE, OUT_DIR, TRUE_BUCKET, TRUE_BUCKET_VARIANTS = (_abs(p) for p in (MC_NTUPLE, OUT_DIR, TRUE_BUCKET, TRUE_BUCKET_VARIANTS))


def out(section):
    """Output folder of a section ('calibration', 'true_bucket', 'data_mc', 'entries'), created if missing."""
    d = f'{OUT_DIR}/{section}'
    os.makedirs(d, exist_ok=True)
    return d


def _configured(label):
    # path the later notebooks read for a product label ('CALIB_CSV 1', 'TRUE_BUCKET', 'BIAS_CORRECTION data', …)
    name, _, key = label.partition(' ')
    value = globals()[name]
    return (value[int(key)] if key.isdigit() else value[key]) if key else value


def check_md5(label, path):
    """Print `label` and `path`; a product with a `SHIPPED_MD5` entry also gets its md5 check, and a warning if `path` is not the configured path of
    the product (the producing notebooks, on what they wrote: the later notebooks read the configured one)."""
    note = ''
    if label in SHIPPED_MD5:
        m = md5(path)
        note = '  md5 = shipped' if m == SHIPPED_MD5[label] else f'  WARNING md5 {m} != shipped {SHIPPED_MD5[label]}'
        if os.path.realpath(path) != os.path.realpath(_configured(label)):
            note += f'\n{"":13s} WARNING: the later notebooks read {label} = {_configured(label)}, not this file (config.py)'
    print(f'{label:13s} {path}{note}')


def show(*names):
    """Print the paths of `names` (any of DATA_NTUPLE, MC_NTUPLE, AD_STORE, CALIB_CSV, TRUE_BUCKET, TRUE_BUCKET_VARIANTS, BIAS_CORRECTION, TRACE_LIST, OUT_DIR); products
    are md5-checked against `SHIPPED_MD5` (`check_md5`), missing inputs raise; warns on another Python than `PYTHON`."""
    if sys.version_info[:2] != PYTHON:
        print(f'WARNING: Python {sys.version_info[0]}.{sys.version_info[1]}, the tech note results used {PYTHON[0]}.{PYTHON[1]} (requirements.txt)')
    for name in names:
        value = globals()[name]
        for key, p in (value.items() if isinstance(value, dict) else [(None, value)]):
            label = f'{name} {key}' if key is not None else name
            if name == 'OUT_DIR':
                print(f'{label:13s} {p}')
                continue
            if not os.path.exists(p):
                raise FileNotFoundError(f'{label} not found: {p!r} -- set it in config.py (README: Quick start)')
            if label in SHIPPED_MD5:
                check_md5(label, p)
            else:
                print(f'{label:13s} {p}')
