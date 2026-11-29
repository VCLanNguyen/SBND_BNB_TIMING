# RWM Calibration (tech note section "RWM Calibration")

Per-time-chunk calibration of SBND BNB bucket timing against the RWM: bucket positions, period, bunch width σ and skewness σR − σL. Applying it puts every entry on its bucket: `calib_time_ns` = entry time − bucket position; `calib_chunk` = CSV row of the entry, `calib_status` = in_spill / before_spill / after_spill / skipped_chunk / bad_time / no_chunk (`apply_calibration.ipynb` step by step, `lib/stacking.py` `apply_to_tree` for the other sections: same output, checked in the notebook).

Method and results: SBND timing tech note (SBN-doc-XXXXX, TODO), Sec. "RWM Calibration".

## Layout

```
calibration/
  calibration.ipynb           ntuple → calibration CSV (one per run)
  overview.ipynb              σ, σR − σL, period, intercept per time chunk vs time (tech note Fig. calib_results_overview)
  segmentation.ipynb          per-segment σ / σR − σL and stacked bunch (tech note Figs. calib_results_segments_run{1,2}, Tabs. segments / no_segment, App. "Run 1 and Run 2 Time Chunks")
  apply_calibration.ipynb     how to apply the calibration CSV to an uncalibrated ntuple, step by step
  lib/
    calib_fit_helpers.py      entries of the ntuple (`common/entries.py`), chunking, bucket finding, period / σ / skewness fits, CSV columns (`CSV_COLS`)
    run_table.py              run table, run groups and splits
    event_timestamps_run1.py  Run 1 registry: covered runs, hard boundaries, bad runs, segments, chunk labels (+ figure markers)
    event_timestamps_run2.py  Run 2 registry (same layout)
    registry.py               window / label / covered-run logic and figure helpers shared by the two registries
    stacking.py               the calibration CSV reader (every section), applying it (entry → CSV row and bucket), stacked-bunch fit
    plot_helpers.py           figures: segment colours (+ black for unstable), per-chunk series, σ time series by segment (also used by data_mc)
    overview.py               figures: calibration outputs vs time, beam-condition markers (also used by true_bucket/sbnd_vs_ad)
    calibration_tables.py     tech note tables: segments, time chunks (LaTeX)
    calibration_paths.py      input / output paths (`set_paths`, `calib_csv`)
```

## Inputs, setup, run

Root README: data ntuples (`config.NTUPLE`), run order, time and memory. Outputs go to `OUT_DIR/calibration/`:

| Notebook | Writes |
|---|---|
| `calibration` | `run{1,2}/sbnd_fine_calibration.csv`; the ntuple entry cache of every section in `OUT_DIR/entries/` |
| `segmentation` | `figures/calib_results_segments_run{1,2}.png`; `tables/tables_segments.tex`, `tables/appendix_chunks.tex` (tech note Tabs. segments / no_segment, App. "Run 1 and Run 2 Time Chunks"); run alone, the entry cache if missing |
| `overview` | `figures/calib_results_overview.png` |
| `apply_calibration` | nothing (table in memory); run alone, the entry cache `OUT_DIR/entries/` if missing |

## Output: `sbnd_fine_calibration.csv` (one per run)

One row per time chunk, in time order; uncalibrated time chunks are kept with empty constants.

| Column | Meaning |
|---|---|
| `run`, `start`, `end`, `entries` | DAQ runs, first / last entry time (UTC, ns), entries of the time chunk |
| `period`, `intercept` (+ `_err`) | bucket spacing P [ns]; x_int = x_first − o P, the period line at bucket 0 of the fixed bucket frame [ns] |
| `sigma`, `sigma_l`, `sigma_r` (+ `_err`) | bunch width σ; σL / σR of the asymmetric fit (skewness σR − σL) [ns] |
| `peak_positions`, `peak_pos_err` | positions x_{0,k} (k = 0 … 80) of the 81 core buckets and their errors δx_{0,k} [ns] |
| `edge_index`, `edge_positions`, `edge_pos_err` | partly filled edge buckets (≤ 2 per side): bucket index k (−2, −1 / 81, 82) and position |
| `window_offset` | period offset o: bucket number = fit index (or edge index) + `window_offset` (same number = same RF bucket in every time chunk) |
| `period_chi2ndof`, `sigma_chi2ndof`, `n_buckets`, `fit_entries` | fit quality, buckets used, entries fitted (= `entries`) |
| `segment`, `segment_status`, `constants`, `bunch_condition`, `logs`, `skip_reason` | stacking segment (1, 2, …), its status (Stable / Unstable), Yes / LowStats / FitFailed, beam condition and supporting log, why skipped |

How to apply it to an uncalibrated ntuple: `apply_calibration.ipynb`. Period P of a segment = median `period` of its fitted chunks (`common.segments.period`; the true bucket uses the segment's chunks with AD traces, `true_bucket/README.md`).

## Changing the calibration

- Time-chunk boundaries, bad runs, segments, chunk labels, covered runs: `lib/event_timestamps_run{1,2}.py` (`FINE_SPLITS`, `BAD_RUNS`, `SEGMENTS`, `CHUNK_NOTES`, `COVERED_RUNS`); segment names and colours: `common/segments.py`; then rerun `calibration.ipynb` and every notebook after it in the README loop (`trace_fits` can be skipped): the later caches see the new CSV md5 and are rebuilt or refused
- New data (more runs, Production Run 2A): `calibration.ipynb` stops on runs outside the registry's `COVERED_RUNS`; add their beam conditions, splits and segment windows first
- Chunk size and fit settings: Setup cell of `calibration.ipynb`, the constants at the top of `lib/calib_fit_helpers.py` and the defaults of its fit functions (`fit_peaks`: window, `_require_good_buckets` / `_require_good_fits`: guards, `build_fine_chunks`: 400-2200 ns histogram in 1 ns bins)
- Fit windows: each bucket ±8 bins (17 bins of 1 ns) about its bin, refit within ±3σ of the fitted centre; edge buckets: Poisson significance in ±4 bins of the period line (`EDGE_SIG_HALF`), then the fixed-H fit in ±8 bins as the core buckets; chunk σ and skewness ±3σ, Poisson-weighted (`common.fit_primitives.SIGMA_WINDOW`, the same window as the RWM trace fits, which the SBND vs raw AD comparison sets side by side); segment stack ±2.5σ, unweighted (`stacking.segment_stack_fit`, figures only; `common.samples.CORE_N`: the core of every comparison of the true bucket and Data/MC sections)
