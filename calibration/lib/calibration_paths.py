"""Input / output paths (str, absolute) -- every file path goes through here.

- Inputs: one TimingCalibAna ntuple per run, any readable path (local or Fermilab, e.g. /exp/sbnd/data/...);
  set by `set_paths` (each notebook's Setup, from `config.py`)
- Outputs: `OUT/run1/`, `OUT/run2/` = calibration CSV `sbnd_fine_calibration.csv`; `ENTRIES` = the ntuple entry cache shared by the sections (`common/entries.py`)
- CSV output: `write_csv(df, path)` (`common/io.py`): one timestamp format everywhere
"""
import os

from common.io import write_csv  # noqa: F401  (paths.write_csv in the notebooks)

RAW_TREE = {1: None, 2: None}    # TimingCalibAna ntuple per run (`set_paths`)
OUT = None                       # output folder (`set_paths`)
RUN1_SBND = RUN2_SBND = None     # OUT/run1, OUT/run2
ENTRIES = None                   # entry cache folder (`set_paths`)


def set_paths(ntuple, out, entries):
    """`ntuple` = {run: path of the run's ntuple}; `out` = output folder (`config.out('calibration')`), creates `out/run1`, `out/run2`;
    `entries` = entry cache folder (`config.out('entries')`)."""
    global OUT, RUN1_SBND, RUN2_SBND, ENTRIES
    for run, p in ntuple.items():
        if not p or not os.path.isfile(p):
            raise FileNotFoundError(f'Run {run} ntuple not found: {p!r} -- set NTUPLE in config.py')
        RAW_TREE[run] = os.path.abspath(p)
    OUT, ENTRIES = os.path.abspath(out), os.path.abspath(entries)
    RUN1_SBND, RUN2_SBND = f'{OUT}/run1', f'{OUT}/run2'
    for d in (RUN1_SBND, RUN2_SBND):
        os.makedirs(d, exist_ok=True)
