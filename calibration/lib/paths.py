"""Input / output paths (str, absolute) -- every file path goes through here.

- Inputs: one TimingCalibAna ntuple per run, any readable path (local or Fermilab, e.g. /exp/sbnd/data/...);
  set by `set_paths` (calibration notebook, Setup)
- Outputs: `OUT/run1/`, `OUT/run2/` = calibration CSV `sbnd_fine_calibration.csv` + lean-entry cache
- CSV output: `write_csv(df, path)` (`common/io.py`): one timestamp format everywhere
"""
import os
from pathlib import Path

from common.io import write_csv  # noqa: F401  (paths.write_csv in the notebooks)

ROOT = str(Path(__file__).resolve().parents[1])

RAW_TREE = {1: None, 2: None}    # TimingCalibAna ntuple per run (`set_paths`)

OUT = f'{ROOT}/output'           # `set_paths(out=)`
RUN1_SBND = f'{OUT}/run1'
RUN2_SBND = f'{OUT}/run2'


def set_paths(ntuple, out=None):
    """`ntuple` = {run: path of the run's ntuple}; `out` = output folder (default `<section>/output`; the notebooks pass `config.out(<section>)`); creates `out/run1`, `out/run2`."""
    global OUT, RUN1_SBND, RUN2_SBND
    for run, p in ntuple.items():
        if not p or not os.path.isfile(p):
            raise FileNotFoundError(f'Run {run} ntuple not found: {p!r} -- set NTUPLE in config.py')
        RAW_TREE[run] = os.path.abspath(p)
    OUT = os.path.abspath(out) if out else OUT
    RUN1_SBND, RUN2_SBND = f'{OUT}/run1', f'{OUT}/run2'
    for d in (RUN1_SBND, RUN2_SBND):
        os.makedirs(d, exist_ok=True)
