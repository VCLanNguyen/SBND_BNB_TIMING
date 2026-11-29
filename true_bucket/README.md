# True Bucket Extraction from Raw RWM Traces

Code for the tech note section "True Bucket Extraction from Raw RWM Traces" of [SBN-doc-50434](https://sbn-docdb.fnal.gov/cgi-bin/sso/ShowDocument?docid=50434).

Run the notebooks in the order below.

## `fetch_traces`

Tech note section "How to Reproduce the Extraction", part 1 "Input Raw RWM Traces". Fetches the raw RWM traces from IFBeam. Optional: needs the Fermilab network, and the shipped trace stores replace it.

- **Inputs:** the trace lists `inputs/traces_run{1,2}.csv`, set in `config.py` as `TRACE_LIST`. They give the traces of the extraction and their fit order. The order sets the bootstrap.
- **Outputs:** the Run 1 and Run 2 raw RWM trace stores. Later notebooks read them through `AD_STORE` in `config.py`. To skip this notebook, untar the shipped copies and point `AD_STORE` to them:

  | Shipped copy | `config.py` | md5 |
  |---|---|---|
  | `run1_rwm_traces.tar` | `AD_STORE[1]` | `2d9e7ea3e666b0c9f032e629f15a4005` |
  | `run2_rwm_traces.tar` | `AD_STORE[2]` | `89a42ff9b8e71f43f2d966c4cd594a8a` |
- **To change:** a new trace store needs new trace lists with the same columns:

  | Column | Meaning |
  |---|---|
  | `run`, `event`, `ts_ns` | DAQ run, SBND event or −1 for a time-sampled trace, event or query time |
  | `status` | 1 = IFBeam record |
  | `fit_row` | fit order, −1 = not fitted |

## `trace_fits`

Tech note section "Extraction Steps", Step 1. Finds the 81 buckets in each raw RWM trace.

- **Time:** 4.0 min, 2.0 GB RAM
- **Inputs:** the trace stores `AD_STORE` and the trace lists `TRACE_LIST`.
- **Outputs** in `OUT_DIR/true_bucket/`: the trace fits `run{1,2}/trace_fits.csv` and `run{1,2}/trace_buckets.npz`.
- **Reruns:** after editing library code, delete `OUT_DIR` and rerun all notebooks.

## `true_bucket`

Tech note section "Extraction Steps", Steps 2 to 5 and Step 6 item 1. Fits H, the taps and the groups of each segment, and gives b before s².

- **Time:** 10.1 min, 2.2 GB RAM
- **Inputs:** the trace stores and trace lists, the trace fits, and the calibration CSVs `CALIB_CSV` from `calibration/calibration`.
- **Outputs** in `OUT_DIR/true_bucket/`: caches for `errors` and `figures`:

  | File | Step | What |
  |---|---|---|
  | `ad_term.npz` | 2 | cable round trip per AD config, from end-of-spill probes |
  | `end_of_spill.npz` | 2 | mean trace after the last bucket per AD config |
  | `corrected_histograms.npz` | 2 | per-bucket histograms of the reflection-corrected traces per segment |
  | `true_bucket_fits.pkl` | 4, 5 | 1 MΩ kernel H, taps and group fits |
- **To change:**
  - **AD configs:** `AD_CONFIGS`, `AD_TERMINATION` in `common/ad_configs.py`. A time chunk with enough traces of a second AD config stops the notebook.
  - **Fixed on the shipped traces:** `TB_RT_LEFTOVER` in `lib/extraction.py`, `ECHOES` and `ECHO_SETS` in `lib/ad_response.py`. A new store does not refit them.

## STOP: run `data_mc/bias_correction` before `errors`

Skip if already done. The s² tune of `errors` uses the data bias correction.

## `errors`

Tech note section "Extraction Steps", Step 6 items 2 and 3. Tunes s² on SBND data and MC, and gives b of each segment with its errors.

- **Time:** 54 min, 4.8 GB RAM, progress in `errors_progress.log`
- **Inputs:** the `true_bucket` caches, `CALIB_CSV`, the data and MC ntuples `DATA_NTUPLE` and `MC_NTUPLE`, and the data bias correction from `data_mc/bias_correction`.
- **Outputs** in `OUT_DIR/true_bucket/`: `true_bucket_density.npz`, `true_bucket_variants.npz`, `true_bucket.csv` and `true_bucket_cov.npz`. `data_mc/prepare_data_mc` and `data_mc/comparison_corrected` read the first two through `TRUE_BUCKET` and `TRUE_BUCKET_VARIANTS` in `config.py`. To skip this section, point them to the shipped copies:

  | File | Shipped copy | md5 |
  |---|---|---|
  | `true_bucket_density.npz` | `true_bucket_density.npz` | `f3c0f4566234110a3ae47168ac60f6f1` |
  | `true_bucket_variants.npz` | `true_bucket_variants.npz` | `40d833252ddd1a86b21590f39b835541` |

### `true_bucket_density.npz`

b per segment, keys `<run>|<seg>|<name>`:
- `tt`, `ff`: time grid from the mode of b [ns], b on it normalised to 1
- `P`: bunch period [ns], median `period` of the segment's time chunks with traces
- `_dens_id`: md5 of the density, the same in `true_bucket_variants.npz`

### `true_bucket_variants.npz`

b of every error variant, keys `<run>|<seg>|<name>`, on the grid `tt` of the nominal b:
- `ref`: nominal b
- `var`, `var_group`: extraction and s² variants, their error group
- `boot`: bootstrap resamples
- `slc`, `slc_frac`: time slices, their fraction of the data
- `_dens_id`: as in the density

### `true_bucket.csv`

One row per segment.

| Column | Meaning |
|---|---|
| `run`, `seg`, `ad_config`, `head_first` | segment, AD config, first bucket of the head group |
| `sl`, `sr`, `bl`, `br` | σL, σR [ns], βL, βR of the agg2 fit to b |
| `rms`, `rms_left`, `rms_right` | RMS of b, overall and per side [ns] |
| `side_L`, `side_R`, `LmR` | side RMS about the mean [ns], 2 × left − 2 × right semi-variance [ns²] |
| `<value>_stat` | bootstrap error |
| `<value>_<group>` | error per group of `TB_ERR_GROUPS` in `lib/extraction.py`, `ripple` for the RMS values only |
| `<value>_window_lo`, `_window_hi` | window error per side, `_window` = the larger |
| `<value>_tot`, `_tot_lo`, `_tot_hi` | total error in quadrature |
| `time_flag`, `pins_flag`, `start_flag` | time slices scatter beyond statistics, variants at another b bound, fit starts disagree |
| `s2_floor` | variants already too wide at s² = 0, taken at s² = 0 |
| `s2`, `rms_ad`, `rms_agg2`, `rms_head` | s² [ns²], RMS before s², RMS of the agg2 fit, RMS of the head group |
| `w_g<m>`, `<shape>_g<m>`, `chi2ndof_g<m>` | per group m = 0 to 3: weight, shape, forward-fit χ²/ndof |

### `true_bucket_cov.npz`

`keys` = `run|seg`, `<value>` = cross-segment covariance, `<value>|rho|<group>` = correlation per error group.

## `results`

Tech note section "Extraction Results". Makes the results figure and tables.

- **Time:** 10 s, 0.3 GB RAM
- **Inputs:** the `errors` outputs and their inputs.
- **Outputs** in `OUT_DIR/true_bucket/`:
  - `figures/ad_results.png`: Fig. ad_results
  - `tables/table_ad_results.tex`: Tab. ad_results
  - `tables/tables_ad_errors.tex`: Tab. ad_errors_rms

## `figures`

Tech note section "Extraction Steps" and App. "True Bucket Extraction per Segment". Makes the plots of every step.

- **Time:** 2.1 min, 2.5 GB RAM
- **Inputs:** the `trace_fits`, `true_bucket` and `errors` outputs and their inputs.
- **Outputs** in `OUT_DIR/true_bucket/`: `figures/ad_step*.png`, `figures/ad_app_*.png`

## `sbnd_vs_ad`

Tech note section "SBND Data and Raw RWM Traces Comparison". Compares SBND data with the raw RWM traces per time chunk.

- **Time:** 13 s, 0.3 GB RAM
- **Inputs:** the trace stores and trace lists, the trace fits, and `CALIB_CSV`.
- **Outputs** in `OUT_DIR/true_bucket/`:
  - `figures/results_sbnd_vs_ad_*.png`: the section figures
  - `tables/table_results_sbnd_vs_ad.tex`: Tab. results_sbnd_vs_ad

## Library

| File in `lib/` | Does |
|---|---|
| `ad_trace.py` | IFBeam queries, trace store, Step 1 trace fit |
| `extraction_inputs.py` | time chunks, segments and their traces |
| `ad_response.py` | R_AD, shape of b, forward fit |
| `extraction.py` | Steps 2 to 6, s² tune, errors, products |
| `s2_inputs.py` | SBND and MC inputs of the s² tune |
| `step_figures.py` | step figures |
| `tb_tables.py` | tech note tables |
| `paths.py` | paths and stamps |
