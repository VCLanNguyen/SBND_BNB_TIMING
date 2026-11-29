# RWM Calibration

Code for the tech note section "RWM Calibration" of [SBN-doc-50434](https://sbn-docdb.fnal.gov/cgi-bin/sso/ShowDocument?docid=50434).

Run the notebooks in the order below.

## `calibration`

Tech note section "Calibration Steps per Time Chunk". Fits the whole beam spill of each time chunk and writes the calibration CSV.

- **Time:** 1.7 min, 3.3 GB RAM
- **Inputs:** the Run 1 and Run 2 data ntuples, made with the [`TimingCalibAna`](https://github.com/SBNSoftware/sbndcode/tree/lnguyen/timing_calibration_module/sbndcode/TimingCalib) module on production release `v10_14_02_10`, set in `config.py` as `DATA_NTUPLE`:

  | File | `config.py` | md5 |
  |---|---|---|
  | `run1_timing_calib_ntuple.root` | `DATA_NTUPLE[1]` | `ee97140b68395c09360ca5ece60dff20` |
  | `run2_timing_calib_ntuple.root` | `DATA_NTUPLE[2]` | `85b9ce86b14592f0d08889a36c015225` |
- **Outputs** in `OUT_DIR/calibration/`: the Run 1 and Run 2 calibration CSVs, and the entry cache `OUT_DIR/entries/` for every section. Later notebooks read the CSVs through `CALIB_CSV` in `config.py`. To skip this notebook, point `CALIB_CSV` to the shipped copies:

  | File | Shipped copy | md5 |
  |---|---|---|
  | `run1/sbnd_fine_calibration.csv` | `run1_calibration.csv` | `c42556d92c6baea1ea59a46df497f40d` |
  | `run2/sbnd_fine_calibration.csv` | `run2_calibration.csv` | `75c0cc15267aa93b04d6131e8348c88c` |
- **Reruns:** after editing library code, delete `OUT_DIR` and rerun all notebooks.
- **To change:**
  - **Time chunks, bad runs, segments, chunk labels, covered runs:** `lib/event_timestamps_run{1,2}.py`. The stable segments in `common/segments.py` must match. Then rerun from `calibration/calibration` in the root README order. `true_bucket/trace_fits` can be skipped.
  - **New data:** `calibration` stops on runs outside `COVERED_RUNS`. Add their beam conditions, splits and segment windows to the registry first.

### The calibration CSV

One row per time chunk, in time order. Chunks without a calibration are kept, with empty constants.

| Column | Meaning |
|---|---|
| `run`, `start`, `end`, `entries` | DAQ runs, first and last entry time [UTC ns], entries in the chunk |
| `period`, `intercept`, `*_err` | bucket spacing P [ns], period line at bucket 0 of the fixed bucket frame [ns] |
| `sigma`, `sigma_l`, `sigma_r`, `*_err` | bunch width σ, σL and σR of the asymmetric fit [ns] |
| `peak_positions`, `peak_pos_err` | positions of the 81 core buckets k = 0 … 80 and their errors [ns] |
| `edge_index`, `edge_positions`, `edge_pos_err` | partly filled edge buckets, up to 2 per side: k = −2, −1, 81, 82 |
| `window_offset` | bucket number = fit index + `window_offset`: the same number is the same RF bucket in every chunk |
| `period_chi2ndof`, `sigma_chi2ndof`, `n_buckets`, `fit_entries` | fit quality, buckets used, entries fitted |
| `segment`, `segment_status` | segment number, Stable or Unstable |
| `constants`, `bunch_condition`, `logs`, `skip_reason` | Yes, LowStats or FitFailed, beam condition and its log, why the chunk was skipped |

The period P of a segment is the median `period` of its fitted chunks.

## `segmentation`

Tech note section "Segmentation by Bunch Width". Shows the segments, groups of time chunks with a similar and stable bunch width, and stacks each segment into one bunch.

- **Time:** 14 s, 1.0 GB RAM
- **Inputs:** the calibration CSVs `CALIB_CSV` from `calibration`, and the data ntuples `DATA_NTUPLE`
- **Outputs** in `OUT_DIR/calibration/`:
  - `figures/calib_results_segments_run{1,2}.png`: Figs. calib_results_run{1,2}
  - `tables/tables_segments.tex`: Tabs. segments, no_segment
  - `tables/appendix_chunks.tex`: App. "Run 1 and Run 2 Time Chunks"

## `overview`

Tech note section "Calibration Results". Shows the calibration outputs of every time chunk against time.

- **Time:** 8 s, 0.3 GB RAM
- **Inputs:** the calibration CSVs `CALIB_CSV` from `calibration`
- **Outputs** in `OUT_DIR/calibration/`:
  - `figures/calib_results_overview.png`: Fig. calib_results_overview

## `apply_calibration`

Tech note section "How to Reproduce the Calibration", part 6 "Apply the Calibration". Shows how to apply the calibration CSV to an uncalibrated ntuple.

- **Time:** 21 s, 2.3 GB RAM
- **Inputs:** the calibration CSVs `CALIB_CSV` from `calibration`, and the data ntuples `DATA_NTUPLE`
- **Outputs:** none. Applying the CSV gives every entry:
  - `calib_time_ns`: entry time − bucket position
  - `calib_chunk`: CSV row of its time chunk
  - `calib_status`: `in_spill`, `before_spill`, `after_spill`, `skipped_chunk`, `bad_time` or `no_chunk`

The other sections apply the CSV with `apply_to_tree` in `lib/stacking.py`, which gives the same output.

## Library

| File in `lib/` | Does |
|---|---|
| `calib_fit_helpers.py` | ntuple entries, time chunks, bucket finding, period, σ and skewness fits, CSV columns |
| `run_table.py` | run table, run groups and splits |
| `event_timestamps_run1.py`, `event_timestamps_run2.py` | registry per run: covered runs, hard boundaries, bad runs, segments, chunk labels, figure markers |
| `registry.py` | logic shared by the two registries: time windows, labels, segment of a chunk, figure helpers |
| `stacking.py` | CSV reader for every section, applying the CSV, stacked-bunch fit per segment |
| `plot_helpers.py` | segment colours, per-chunk series, σ time series by segment |
| `overview.py` | calibration outputs vs time, beam-condition markers |
| `calibration_tables.py` | tech note tables |
| `calibration_paths.py` | input and output paths |
