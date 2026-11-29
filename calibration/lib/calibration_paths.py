"""Input / output paths (str, absolute) -- every file path goes through here.

- Inputs: one TimingCalibAna ntuple per run, a POSIX path (local disk or a mounted Fermilab area, e.g. /exp/sbnd/data/...);
  set by `set_paths` (each notebook's Setup, from `config.py`)
- Outputs: `OUT/run1/`, `OUT/run2/` = calibration CSV `sbnd_fine_calibration.csv` (`calib_csv`); `ENTRIES` = the ntuple entry cache shared by the
  sections (`common/entries.py`)
"""
import os

RAW_TREE = {1: None, 2: None}    # TimingCalibAna ntuple per run (`set_paths`)
OUT = None                       # output folder (`set_paths`)
ENTRIES = None                   # entry cache folder (`set_paths`)


def set_paths(ntuple, out, entries):
    """`ntuple` = {run: path of the run's ntuple}; `out` = output folder (`config.out('calibration')`), creates `out/run1`, `out/run2`;
    `entries` = entry cache folder (`config.out('entries')`)."""
    global OUT, ENTRIES
    for run, p in ntuple.items():
        if not p or not os.path.isfile(p):
            raise FileNotFoundError(f'Run {run} ntuple not found: {p!r} -- set DATA_NTUPLE in config.py')
        RAW_TREE[run] = os.path.abspath(p)
    OUT, ENTRIES = os.path.abspath(out), os.path.abspath(entries)
    for run in (1, 2):
        os.makedirs(f'{OUT}/run{run}', exist_ok=True)


def calib_csv(run):
    """Calibration CSV written by `calibration.ipynb` for the run: `OUT/run<run>/sbnd_fine_calibration.csv`."""
    return f'{OUT}/run{run}/sbnd_fine_calibration.csv'
