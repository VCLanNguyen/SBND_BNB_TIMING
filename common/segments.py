"""Segments as named in the tech note (Sec. "Segmentation by Bunch Width"), and the time-chunk membership rule.

- `SEGMENTS`: the stable segments in time order, (run, key); Run 1 Before Rotation B is unstable (no true bucket, no Data/MC comparison);
  `check_registry`: the same as the calibration registry's stable segments
- `SEG_NAMES`: key → tech note name; `run_segments`: the stable segments of a run → name; `SEG_COLORS`: key → colour of every segment figure;
  `UNSTABLE_COLOR` for unstable segments and for chunks not in a segment
- The segment time boundaries, stability and descriptions live in the calibration registry (`calibration/lib/event_timestamps_run{1,2}.py`)
- `chunk_mask`: the one rule for what belongs to a time chunk (SBND entries, RWM traces); `period`: the one rule for the period P of a set of chunks
"""
import ast

import numpy as np

SEGMENTS = [(1, 'before_a'), (1, 'before_c'), (1, 'during'), (1, 'after'), (2, 'wide'), (2, 'normal_a'), (2, 'normal_b'), (2, 'narrow')]
SEG_NAMES = {'before_a': 'Before Rotation A', 'before_b': 'Before Rotation B', 'before_c': 'Before Rotation C', 'during': 'Rotation',
             'after': 'After Rotation', 'wide': 'Wide', 'normal_a': 'Normal A', 'normal_b': 'Normal B', 'narrow': 'Narrow'}
SEG_COLORS = {'before_a': 'tab:blue', 'before_c': 'tab:olive', 'during': 'tab:orange', 'after': 'tab:purple',
              'wide': 'tab:cyan', 'normal_a': 'tab:green', 'normal_b': 'tab:brown', 'narrow': 'tab:pink'}
UNSTABLE_COLOR = 'k'


def check_registry(run, ev):
    """Raises unless the stable segments of the run in `SEGMENTS` are those of its calibration registry `ev` (`STACK_SEGMENTS` − `UNSTABLE_SEGMENTS`)."""
    mine, reg = [s for r, s in SEGMENTS if r == run], [s for s in ev.STACK_SEGMENTS if s not in ev.UNSTABLE_SEGMENTS]
    if set(mine) != set(reg):
        raise ValueError(f'Run {run}: stable segments differ, common/segments.py SEGMENTS {mine} vs the calibration registry {reg} -- edit both')


def run_segments(run):
    """Stable segments of the run in time order → tech note name."""
    return {s: SEG_NAMES[s] for r, s in SEGMENTS if r == run}


def seg_title(run, seg):
    """'Run 1 Before Rotation A'."""
    return f'Run {run} {SEG_NAMES[seg]}'


def chunk_mask(df, runs, start, end):
    """Rows of `df` (columns `run`, `ts`) in one time chunk: run in `runs` (run numbers, or their list as written in the calibration CSV), start ≤ ts ≤ end
    (both ends inclusive: a chunk's start / end are its own first / last entry)."""
    if isinstance(runs, str):
        runs = ast.literal_eval(runs)
    return df['run'].isin(np.atleast_1d(runs)).values & (df['ts'] >= start).values & (df['ts'] <= end).values


def period(chunks):
    """Period P [ns] of a set of time chunks (calibration CSV rows): median of their `period`. Calibration figures and the Data/MC comparison use every
    fitted chunk of a segment (`samples.segment_period`); the true bucket and its s² tune use the segment's chunks with AD traces
    (`extraction_inputs.select_chunks`)."""
    return float(chunks['period'].median())


def seg_labels(ev):
    """Segment key → tech note name of a run registry `ev` (`calibration/lib/event_timestamps_run{1,2}.py`), in segment order; unstable segments marked."""
    return {s: SEG_NAMES[s] + (' (Unstable)' if s in ev.UNSTABLE_SEGMENTS else '') for s in ev.STACK_SEGMENTS}


def median_3sigma(x):
    """Median and 3 × spread of the values `x` (time chunks of a segment), spread = (q84 − q16) / 2 (not the bunch width σ), NaN left out → (median, 3 × spread)."""
    q16, med, q84 = np.nanquantile(np.asarray(x, float), [0.16, 0.5, 0.84])
    return float(med), float(3 * (q84 - q16) / 2)
