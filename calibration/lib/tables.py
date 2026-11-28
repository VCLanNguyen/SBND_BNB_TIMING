"""Tech note tables of the calibration results (Sec. "Segmentation by Bunch Width" Tabs. segments / no_segment, Appendix "Run 1 and Run 2
Time Chunks"), written as LaTeX by `segmentation.ipynb`.

- `load`: rows of a calibration CSV; `segment_summary`: per-segment median ± 3σ of σ, σR − σL (as the segmentation figure legends)
- `segment_tables`, `chunk_appendix`: lines of `tables_segments.tex`, `appendix_chunks.tex`
"""
import csv
from datetime import datetime

import numpy as np

import event_timestamps_run1
import event_timestamps_run2
from common.segments import SEG_NAMES

COND_TEXT = {'Width Changing': 'Width change', 'Step Changing': 'Offset step', 'Width + Step Changing': 'Width change + offset step'}   # CSV bunch_condition → TN wording
CONST_TEXT = {'LowStats': 'Too few entries', 'FitFailed': 'Fit failed'}   # CSV constants → TN wording
REG = {1: event_timestamps_run1.SEGMENTS, 2: event_timestamps_run2.SEGMENTS}
SEG_NAME = {run: {str(r[0]): SEG_NAMES[r[1]] for r in REG[run] if r[0] is not None} for run in (1, 2)}   # segment number → tech note name


def stamp(t):
    return datetime.strptime(t[:19], '%Y-%m-%d %H:%M:%S')


def fmt(dt):
    return dt.strftime('%d-%b-%Y') + r'\newline ' + dt.strftime('%H:%M:%S')


def duration(td):
    mins = round(td.total_seconds() / 60)
    d, rem = divmod(mins, 1440)
    h, m = divmod(rem, 60)
    if d:
        return f'{d}\\,d {h}\\,h'
    if h:
        return f'{h}\\,h {m}\\,min'
    return f'{m}\\,min'


def table(run, rows):
    out = [rf'\subsection{{Run {run} Time Chunks}}', rf'\label{{app:chunks_run{run}}}', '',
           rf'{len(rows)} chunks.', '',
           r'\begingroup\scriptsize\setlength{\tabcolsep}{2.3pt}',
           r'\begin{longtable}{r l l l r l >{\raggedright\arraybackslash}p{2.4cm} l}',
           r'\toprule \# & Start & End & Duration & Entries & Constants & Bunch condition & Segment \\ \midrule \endfirsthead',
           r'\toprule \# & Start & End & Duration & Entries & Constants & Bunch condition & Segment \\ \midrule \endhead',
           r'\endfoot', r'\bottomrule \endlastfoot']
    for i, r in enumerate(rows, 1):
        t0, t1 = stamp(r['start']), stamp(r['end'])
        seg = SEG_NAME[run].get(r['segment'].split('.')[0], '')
        cond = '' if r['bunch_condition'] == '-' else COND_TEXT.get(r['bunch_condition'], r['bunch_condition'])
        start, end = t0.strftime('%d-%b-%Y %H:%M'), t1.strftime('%d-%b-%Y %H:%M')
        entries = f'{int(r["entries"]):,}'.replace(',', r'\,')   # thin-space thousands separator (TN convention)
        out.append(rf'{i} & {start} & {end} & {duration(t1 - t0)} & {entries} & {CONST_TEXT.get(r["constants"], r["constants"])} & {cond} & {seg} \\')
    out += [r'\end{longtable}', r'\endgroup', '']
    return out


def load(csv_path):
    """Rows of a calibration CSV (dicts of strings), in time order."""
    with open(csv_path) as f:
        return sorted(csv.DictReader(f), key=lambda r: r['start'])


def segment_summary(seg_df):
    """Median ± 3σ (σ = (q84 − q16) / 2) of σ and σR − σL over the fitted time chunks of every segment, as the segmentation figure legends;
    `seg_df` = {run: `assign_segments(load_calibration(csv), registry)`} → {(run, segment key): row}."""
    out = {}
    for run, d in seg_df.items():
        for seg, g in d.groupby('seg'):
            row = dict(chunks=len(g))
            for col in ('sigma', 'rl_asym'):
                q16, med, q84 = g[col].quantile([0.16, 0.5, 0.84])
                row[f'{col}_median'], row[f'{col}_3sigma'] = round(med, 2), round(3 * (q84 - q16) / 2, 2)
            out[(run, seg)] = row
    return out


def segment_tables(rows, summ):
    """Tab. segments (chunks per segment + median ± 3σ of P, σ, σR − σL) and Tab. no_segment (chunks without a segment, by reason);
    `rows` = {run: `load`}, `summ` = `segment_summary` → lines of the .tex file."""
    out = [r'\begin{table}[htbp]', r'    \centering',
           r'    \caption{Bunch-width segments of Run 1 and Run 2. From / To: first entry of the segment and first entry after it. '
           r'$P$, $\sigma$, $\sigma_R - \sigma_L$: median $\pm 3\sigma$ of the time-chunk values, not given for the unstable segment.}',
           r'    \label{tab:segments}', r'    \footnotesize\setlength{\tabcolsep}{2.5pt}', r'    \begin{tabular}{llllrccc}', r'        \toprule',
           r'        Segment & From & To & Status & Chunks & \shortstack{$P$\\{[ns]}} & \shortstack{$\sigma$\\{[ns]}} & \shortstack{$\sigma_R - \sigma_L$\\{[ns]}} \\', r'        \midrule']
    pm = lambda r, col: f"${float(r[col + '_median']):.2f} \\pm {float(r[col + '_3sigma']):.2f}$"
    edge = lambda t, open_: open_ if t is None else t.strftime('%d-%b-%Y')
    for run in (1, 2):
        out.append(rf'        \multicolumn{{8}}{{l}}{{\textbf{{Run {run}}}}} \\')
        segs = sorted((r for r in REG[run] if r[0] is not None), key=lambda r: r[0])
        for i, (num, name, wins, status, state, _) in enumerate(segs):
            n = sum(r['segment'].split('.')[0] == str(num) for r in rows[run])
            span = (rf'\multicolumn{{2}}{{l}}{{{len(wins)} narrow-bunch periods}}' if len(wins) > 1
                    else f'{edge(wins[0][0], "Run start")} & {edge(wins[0][1], "Run end")}')
            sm = summ.get((run, name), dict(chunks=0))
            assert int(sm['chunks']) == n, (run, name, sm['chunks'], n)   # registry segments = CSV labels
            per = np.array([float(r['period']) for r in rows[run] if r['segment'].split('.')[0] == str(num) and r['constants'] == 'Yes'])
            q16, med, q84 = np.quantile(per, [0.16, 0.5, 0.84])   # P column (cited by the tech note Step C2): median ± 3σ of the chunk periods, as σ
            vals = '-- & -- & --' if status == 'Unstable' else f"${med:.4f} \\pm {3 * (q84 - q16) / 2:.4f}$ & {pm(sm, 'sigma')} & {pm(sm, 'rl_asym')}"
            out.append(f"        {SEG_NAME[run][str(num)]} & {span} & {status} & {n} & {vals} \\\\")
        out.append(r'        \midrule' if run == 1 else r'        \bottomrule')
    out += [r'    \end{tabular}', r'\end{table}', '',
            r'\begin{table}[htbp]', r'    \centering', r'    \caption{Time chunks without a segment.}', r'    \label{tab:no_segment}',
            r'    \small', r'    \begin{tabular}{llr}', r'        \toprule', r'        Run & Reason & Chunks \\', r'        \midrule']
    for run in (1, 2):
        no_const = sum(r['constants'] != 'Yes' for r in rows[run])
        short = sum(r['constants'] == 'Yes' and not r['segment'] for r in rows[run])
        out += [f'        Run {run} & No constants (too few entries or fit failed) & {no_const} \\\\',
                f'              & Short beam state & {short} \\\\', r'        \midrule' if run == 1 else r'        \bottomrule']
    return out + [r'    \end{tabular}', r'\end{table}', '']


def chunk_appendix(rows):
    """Appendix "Run 1 and Run 2 Time Chunks": intro + one longtable per run; `rows` = {run: `load`} → lines of the .tex file."""
    def seg_count(run):
        n = {st: sum(r[0] is not None and r[3] == st for r in REG[run]) for st in ('Stable', 'Unstable')}
        word = lambda k, st: f"{k} {st.lower()} segment{'s' if k != 1 else ''}"
        return word(n['Stable'], 'Stable') + (f" and {word(n['Unstable'], 'Unstable')}" if n['Unstable'] else '')
    lines = [r'\section{Run 1 and Run 2 Time Chunks}', r'\label{app:chunks}', '',
             r'The tables list every time chunk of the RWM calibration (Sec.~\ref{sec:calib_chunks}), one row per chunk, in time order.',
             r'Each row gives the time range of the chunk, its entries, whether it has calibration constants, its bunch condition and its segment (Sec.~\ref{sec:calib_segmentation}).',
             r'The columns are:',
             r'\begin{itemize}',
             r'    \item \textbf{\#:} Chunk number per run, in time order.',
             r'    \item \textbf{Start / End:} First and last entry of the chunk (UTC, to the minute).',
             r'    \item \textbf{Duration:} End minus start.',
             r'    \item \textbf{Entries:} Number of entries in the chunk.',
             r'    \item \textbf{Constants:} Yes = fitted; Too few entries = not fitted; Fit failed = fit did not pass its guards.',
             r'    \item \textbf{Bunch condition:} Stable, or why the chunk is not (bunch width change and / or bunch offset step); empty when not labelled.',
             r'    \item \textbf{Segment:} A segment groups time chunks with similar beam conditions (Sec.~\ref{sec:calib_segmentation}). '
             rf'Run 1 has {seg_count(1)}; Run 2 has {seg_count(2)} (Tab.~\ref{{tab:segments}}). '
             r'Tab.~\ref{tab:no_segment} summarises the time chunks without a segment.',
             r'\end{itemize}', '']
    for run in (1, 2):
        lines += table(run, rows[run])
    return lines
