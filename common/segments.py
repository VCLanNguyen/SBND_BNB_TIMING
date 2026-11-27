"""Segments as named in the tech note (Sec. "Segmentation by Bunch Width").

- `SEGMENTS`: the stable segments in time order, (run, key); Run 1 Before Rotation B is unstable (no true bucket, no Data/MC comparison)
- `SEG_NAMES`: key → tech note name; `SEG_COLORS`: key → colour of every segment figure; `UNSTABLE_COLOR` for unstable segments
- The segment time boundaries, stability and descriptions live in the calibration registry (`calibration/lib/event_timestamps_run{1,2}.py`)
"""
SEGMENTS = [(1, 'before_a'), (1, 'before_c'), (1, 'during'), (1, 'after'), (2, 'wide'), (2, 'normal_a'), (2, 'normal_b'), (2, 'narrow')]
SEG_NAMES = {'before_a': 'Before Rotation A', 'before_b': 'Before Rotation B', 'before_c': 'Before Rotation C', 'during': 'Rotation',
             'after': 'After Rotation', 'wide': 'Wide', 'normal_a': 'Normal A', 'normal_b': 'Normal B', 'narrow': 'Narrow'}
SEG_COLORS = {'before_a': 'tab:blue', 'before_c': 'tab:olive', 'during': 'tab:orange', 'after': 'tab:purple',
              'wide': 'tab:cyan', 'normal_a': 'tab:green', 'normal_b': 'tab:brown', 'narrow': 'tab:pink'}
UNSTABLE_COLOR = 'k'


def seg_title(run, seg):
    """'Run 1 Before Rotation A'."""
    return f'Run {run} {SEG_NAMES[seg]}'
