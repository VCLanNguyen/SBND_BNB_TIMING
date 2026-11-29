"""Input paths of SBND_BNB_TIMING -- the only file to edit before running the notebooks (README: Inputs).

- External inputs: data ntuples, MC ntuple, raw RWM trace stores (Fermilab copies listed in the README with their md5)
- Products of earlier sections: by default read from this repo's output (run Secs. 6 → 7 → 8 in order); to run a later section alone, point
  `CALIB_CSV` / `TRUE_BUCKET` / `TRUE_BUCKET_VARIANTS` to the shipped copies (README: Inputs)
- Every notebook Setup calls `show(...)`: prints each path it uses and warns when a product's md5 differs from the shipped one
"""
import os

from common.io import md5

ROOT = os.path.dirname(os.path.abspath(__file__))

# ===== Set these paths =====
NTUPLE = {1: '/path/to/run1_timing_calib_ntuple.root',     # data ntuples (TimingCalibAna module)
          2: '/path/to/run2_timing_calib_ntuple.root'}
MC_TREE = '/path/to/mc_v2_tempvisfix.root'                 # MC ntuple (TimingCalibAna module)
AD_STORE = {1: '/path/to/run1_rwm_traces',                 # raw RWM trace stores: folders of run_<DAQ run>.npz (untarred)
            2: '/path/to/run2_rwm_traces'}
OUT_DIR = f'{ROOT}/output'                                 # every notebook writes here: OUT_DIR/{calibration,true_bucket,data_mc,entries}

# ===== Products of earlier sections (default: this repo's output) =====
CALIB_CSV = {run: f'{OUT_DIR}/calibration/run{run}/sbnd_fine_calibration.csv' for run in (1, 2)}   # Sec. 6 → Secs. 7, 8
TRUE_BUCKET = f'{OUT_DIR}/true_bucket/true_bucket_density.npz'                                      # Sec. 7 → Sec. 8
TRUE_BUCKET_VARIANTS = f'{OUT_DIR}/true_bucket/true_bucket_variants.npz'                           # Sec. 7 → Sec. 8 (MC error band from b)

# md5 of the shipped products (tech note results); a different md5 = a different calibration / true bucket than the tech note
SHIPPED_MD5 = {'CALIB_CSV 1': 'fd22224e055cbedb71b5225cc169ca97', 'CALIB_CSV 2': 'a0dd95dcdb4043549a027c2bf2b13fa1',
               'TRUE_BUCKET': 'b5cc8a12cae7292185cb534a13c83257', 'TRUE_BUCKET_VARIANTS': 'f8de62b1c12d4ba984a461d2b364c4fa'}


def out(section):
    """Output folder of a section ('calibration', 'true_bucket', 'data_mc'), created if missing."""
    d = f'{OUT_DIR}/{section}'
    os.makedirs(d, exist_ok=True)
    return d


def check_md5(label, path):
    """Print `label` and `path`; a product with a `SHIPPED_MD5` entry also gets its md5 check (the producing notebooks, on what they wrote)."""
    note = ''
    if label in SHIPPED_MD5:
        m = md5(path)
        note = '  md5 = shipped' if m == SHIPPED_MD5[label] else f'  WARNING md5 {m} != shipped {SHIPPED_MD5[label]}'
    print(f'{label:13s} {path}{note}')


def show(*names):
    """Print the paths of `names` (any of NTUPLE, MC_TREE, AD_STORE, CALIB_CSV, TRUE_BUCKET, TRUE_BUCKET_VARIANTS, OUT_DIR); products are md5-checked against
    `SHIPPED_MD5` (`check_md5`), missing inputs raise."""
    for name in names:
        value = globals()[name]
        for key, p in (value.items() if isinstance(value, dict) else [(None, value)]):
            label = f'{name} {key}' if key is not None else name
            if name == 'OUT_DIR':
                print(f'{label:13s} {p}')
                continue
            if not os.path.exists(p):
                raise FileNotFoundError(f'{label} not found: {p!r} -- set it in config.py (README: Inputs)')
            check_md5(label, p)
