"""File helpers shared by the sections: the CSV writer (one timestamp format everywhere) and the md5 of a file."""
import hashlib

import numpy as np
import pandas as pd


def md5(path):
    """md5 hex digest of a file (read in 16 MB blocks)."""
    h = hashlib.md5()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 24), b''):
            h.update(b)
    return h.hexdigest()


def write_csv(df, path):
    """`df.to_csv(path, index=False)` with every datetime column (datetime64 or object of Timestamps) as 'YYYY-MM-DD HH:MM:SS.fffffffff',
    empty for NaT; other columns unchanged."""
    out = df.copy()
    for c in out.columns:
        s = out[c]
        if s.dtype == object and len(s.dropna()) and s.dropna().map(lambda v: isinstance(v, pd.Timestamp)).all():
            s = pd.to_datetime(s)
        if pd.api.types.is_datetime64_any_dtype(s):
            txt = np.char.replace(np.datetime_as_string(s.values.astype('datetime64[ns]'), unit='ns'), 'T', ' ')
            out[c] = np.where(s.isna().values, '', txt)
    out.to_csv(path, index=False)
