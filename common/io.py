"""File helpers shared by the sections: the CSV writer (one timestamp format everywhere), the md5 of a file, JSON input stamps, and the TimingCalibAna
ntuple constants."""
import hashlib
import json
import os

import numpy as np
import pandas as pd

TREE = 'timingcalib/timingCalibTree'            # TimingCalibAna ntuple tree
RWM_MAX_UINT64 = np.iinfo(np.uint64).max       # invalid RWM timestamp default on sbnobj develop (gen2: 0)
NO_VALUE = -9000                               # ntuple value ≤ this = not set (TimingCalibAna default −9999), e.g. no corrected flash time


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


def write_stamp(path, stamp):
    """JSON stamp of the inputs a cache or product was made from (`stamp` dict); written after the files it describes."""
    with open(path, 'w') as f:
        json.dump(stamp, f)


def stamp_matches(path, stamp):
    """True if the JSON stamp at `path` exists and equals `stamp` (compared as written: tuples → lists)."""
    if not os.path.exists(path):
        return False
    with open(path) as f:
        return json.load(f) == json.loads(json.dumps(stamp))
