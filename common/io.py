"""File helpers shared by the sections: the CSV writer (one timestamp format everywhere), the md5 of a file, JSON input stamps, atomic writes, and the
TimingCalibAna ntuple constants.

- Stamp convention: a file input = `file_stamp` (path, mtime, size); a product read from another section = its md5 instead
- A cache or product is written to a temporary file and renamed (`atomic`); its stamp is removed before (`clear_stamp`) and written after it
  (`write_stamp`): a crash leaves no valid-looking stamp
"""
import contextlib
import hashlib
import json
import os

import numpy as np
import pandas as pd

TREE = 'timingcalib/timingCalibTree'            # TimingCalibAna ntuple tree
RWM_MAX_UINT64 = np.iinfo(np.uint64).max       # invalid RWM timestamp default on sbnobj develop (gen2: 0)
NO_VALUE = -9000                               # ntuple value ≤ this = not set (TimingCalibAna default −9999), e.g. no corrected flash time

DENS_ID_KEY = '_dens_id'                        # key in true_bucket_density.npz + true_bucket_variants.npz: md5 of the density arrays (written by
                                                # true_bucket/errors.ipynb, compared by data_mc/)
ERRORS_STAMP = 'errors_inputs.json'             # stamp of the true_bucket/errors.ipynb products, next to them (true_bucket/lib/paths.py, data_mc/lib/inputs.py)


def md5(path):
    """md5 hex digest of a file (read in 16 MB blocks)."""
    h = hashlib.md5()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 24), b''):
            h.update(b)
    return h.hexdigest()


def file_stamp(path):
    """Stamp of one input file: absolute path, mtime, size."""
    return dict(path=os.path.abspath(path), mtime=os.path.getmtime(path), size=os.path.getsize(path))


@contextlib.contextmanager
def atomic(path):
    """`with atomic(path) as tmp:` write to `tmp` (same folder and extension), renamed to `path` only if the block finishes."""
    root, ext = os.path.splitext(path)
    tmp = f'{root}.tmp{os.getpid()}{ext}'
    try:
        yield tmp
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)


def write_csv(df, path):
    """`df.to_csv(path, index=False)` with every datetime column (datetime64 or object of Timestamps) as 'YYYY-MM-DD HH:MM:SS.fffffffff',
    empty for NaT; other columns unchanged; written atomically."""
    out = df.copy()
    for c in out.columns:
        s = out[c]
        if s.dtype == object and len(s.dropna()) and s.dropna().map(lambda v: isinstance(v, pd.Timestamp)).all():
            s = pd.to_datetime(s)
        if pd.api.types.is_datetime64_any_dtype(s):
            txt = np.char.replace(np.datetime_as_string(s.values.astype('datetime64[ns]'), unit='ns'), 'T', ' ')
            out[c] = np.where(s.isna().values, '', txt)
    with atomic(path) as tmp:
        out.to_csv(tmp, index=False)


def clear_stamp(path):
    """Remove the stamp at `path` (before rewriting what it describes)."""
    if os.path.exists(path):
        os.remove(path)


def write_stamp(path, stamp):
    """JSON stamp of the inputs a cache or product was made from (`stamp` dict); written atomically, after the files it describes."""
    with atomic(path) as tmp:
        with open(tmp, 'w') as f:
            json.dump(stamp, f)


def stamp_matches(path, stamp):
    """True if the JSON stamp at `path` exists, reads, and equals `stamp` (compared as written: tuples → lists)."""
    try:
        with open(path) as f:
            return json.load(f) == json.loads(json.dumps(stamp))
    except (OSError, ValueError):
        return False
