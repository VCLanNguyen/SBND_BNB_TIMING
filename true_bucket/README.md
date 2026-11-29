# True Bucket from Raw RWM Traces (tech note section "True Bucket Extraction from Raw RWM Traces")

True bucket b per segment from the raw RWM traces: the proton time distribution of one BNB bucket, before any detector response. The raw traces of the accelerator RWM scope (IFBeam device `E:NBMI12WV[]`) are cleaned of cable reflections, aligned into 4 bucket groups, and b is found by a forward fit through the AD hardware response R_AD. MC draws its bucket times from b.

Method and results: SBND timing tech note (SBN-doc-XXXXX, TODO), Sec. "True Bucket Extraction from Raw RWM Traces".

## Layout

```
true_bucket/
  fetch_traces.ipynb      optional: rebuild the raw-trace store from IFBeam (Fermilab network)
  trace_fits.ipynb        Step 1: fit every trace (81 buckets, positions, period, σ, QC)
  true_bucket.ipynb       Steps 2-6: reflections removed, 4 groups, R_AD, forward fit → b per segment
  errors.ipynb            Step 6 items 2-3: s² tune (SBND data and MC of `data_mc/`, data bias-corrected; `data_mc/bias_correction.ipynb` first), b per segment, total errors + cross-segment covariance + b of every error variant
  results.ipynb           results figure and tables (tech note Fig. ad_results, Tab. ad_results, App. Tab. ad_errors_rms)
  figures.ipynb           tech note figures of Steps 1-6 and of the appendix "True Bucket Extraction per Segment"
  sbnd_vs_ad.ipynb        SBND data vs raw RWM traces per time chunk (tech note Sec. "SBND Data and Raw RWM Traces Comparison")
  lib/
    ad_trace.py           IFBeam queries, raw-trace store, Step 1 trace fit (sample interval `SAMPLE_NS`)
    extraction_inputs.py  time chunks and segments from the calibration CSV, traces per segment (of the segment's AD config)
    ad_response.py        R_AD (cable, scope, echoes, taps, 1 MΩ H), true-bucket shape, forward fit
    extraction.py         Steps 2-6 over the whole spill, s² tune, errors, products on disk
    s2_inputs.py          SBND and MC inputs of the s² tune: the `data_mc/` samples with the data bias correction (`common/samples.py`, `common/bias_correction.py`)
    step_figures.py       tech note figures of the extraction steps (`figures.ipynb`)
    tb_tables.py          tech note tables: ad_results, ad_errors_rms (LaTeX)
    paths.py              input / output paths (`set_paths`), stamps of the Step 1 fits, the caches and the errors products
  inputs/
    traces_run{1,2}.csv   every stored trace key (run, event, ts_ns, status); `fit_row` ≥ 0 = trace of the extraction, in fit order; every reader of the store takes these keys only (`paths.trace_list`); default of `config.TRACE_LIST`
```

## Inputs, setup, run

Root README: raw-trace stores (`config.AD_STORE`), calibration CSVs (`config.CALIB_CSV`, from `calibration/`), data and MC ntuples (`config.NTUPLE`, `config.MC_TREE`, s² tune only), run order, time and memory.

- Shipped with the repo: `inputs/traces_run{1,2}.csv` (which traces the extraction fits, and in which order: the order sets the bootstrap); another list: `config.TRACE_LIST` (columns: root README, TODO)
- SBND inputs: the β range 1.8-2.4 (`AD_B_COND` in `lib/ad_response.py`; a fixed constant, from the β of b tuned on SBND data: `AD_B_MIN`) and the s² of AD config 2.1 (`AD_B_S2_CONFIGS`), tuned in `errors.ipynb` (`s2_tune` in `lib/extraction.py`, inputs `lib/s2_inputs.py`) on the SBND data of the AD-matched time chunks (preselection + data bias correction of `data_mc/`) and MC; its error range = the lowest / highest per-segment s²
- Measured on the shipped traces, not refit on other stores: `TB_RT_LEFTOVER` (`lib/extraction.py`), `ECHOES` / `ECHO_SETS` (`lib/ad_response.py`)
- Outputs go to `OUT_DIR/true_bucket/`:

| Notebook | Writes |
|---|---|
| `fetch_traces` (optional) | `AD_STORE` (missing keys only) |
| `trace_fits` | `run{1,2}/trace_fits.csv`, `trace_buckets.npz` + their stamp `trace_fits.json` (trace list, store files) |
| `true_bucket` | caches (`ad_term.npz`, `end_of_spill.npz`, `corrected_histograms.npz`, `true_bucket_fits.pkl`: b before s²) + their input stamp `true_bucket_inputs.json` |
| `errors` | s² tune → at the end `true_bucket.csv`, `true_bucket_cov.npz`, `true_bucket_variants.npz`, `true_bucket_density.npz` + their stamp `errors_inputs.json` (checked by `results`, `figures`); `errors_progress.log` |
| `results` | `figures/ad_results.png`, `tables/table_ad_results.tex`, `tables/tables_ad_errors.tex` |
| `figures` | `figures/ad_*.png` |
| `sbnd_vs_ad` | `figures/results_sbnd_vs_ad_{sigma,rl_asym,period,intercept,quad}.png`, `tables/table_results_sbnd_vs_ad.tex` |

## Outputs

- `true_bucket_density.npz`: per segment (`<run>|<seg>|tt`, `ff`, `P`): b on a fine grid (`tt` [ns] from the mode, `ff` normalised to 1), bunch period P [ns] = median `period` of the segment's chunks with AD traces (`extraction_inputs.select_chunks`, `common.segments.period`; `data_mc/` uses all its fitted chunks); `_dens_id` = md5 of the density arrays, the same in `true_bucket_variants.npz`
- `true_bucket.csv`: one row per segment:

| Column | Meaning |
|---|---|
| `run`, `seg`, `ad_config`, `head_first` | segment, its AD config (1.1, 1.3, 2.1, 2.2), first bucket k of the head group (k = 0 … 80) |
| `sl`, `sr`, `bl`, `br` | shape of b: σL, σR [ns], βL, βR (agg2 fitted to the mixture) |
| `rms`, `rms_left`, `rms_right` | RMS of b, and per side [ns] |
| `side_L`, `side_R`, `LmR` | side RMS about the mean [ns], 2 × left − 2 × right semi-variance [ns²] |
| `<value>_stat` | bootstrap error |
| `<value>_<group>` | error per source (names of `TB_ERR_GROUPS` in `lib/extraction.py`, CSV columns in that order; the tech note table lists them as `lib/tb_tables.py` `ROWS`): `window`, `weights`, `taps`, `taps procedure`, `hardware`, `echo model`, `scope`, `alignment`, `H(2.1)`, `H skew` (extraction choices), `s2`, `reflection` (extraction choice), `ripple` (`rms`, `rms_left`, `rms_right` only, NaN for the shape), `time` |
| `<value>_window_lo`, `_window_hi` | window error per side; `_window` = the larger |
| `<value>_tot` (`_tot_lo`, `_tot_hi`) | total error, all of the above in quadrature (window per side) |
| `time_flag`, `pins_flag`, `start_flag`, `s2_floor` | time scatter > statistics; variants with a b condition at a different bound; variants whose two fit starts disagree; variants whose b is wider than the SBND data allow already at s² = 0 (taken at s² = 0; any other failed s² retune stops `errors.ipynb`) |
| `s2`, `rms_ad`, `rms_agg2`, `rms_head` | s² [ns²]; RMS before the s² smear; RMS of the agg2 fit; RMS of the head-group b |
| `w_g<m>`, `<shape>_g<m>`, `chi2ndof_g<m>` | per group m = 0-3 (head, Groups 1-3): weight, b shape, forward-fit χ²/ndof |
- `true_bucket_cov.npz`: `keys` (run|seg), `<value>` = cross-segment covariance, `<value>|rho|<group>` = correlation per error group
- `true_bucket_variants.npz`: per segment (`<run>|<seg>|<name>`), b of every error variant as its mixture density at its s² (as the nominal b), on the grid `tt` of the nominal b (mode at 0): `ref` (= the nominal b), `var` + `var_group` (extraction choices, s²), `boot` (bootstrap), `slc` + `slc_frac` (time slices); `_dens_id` (as the density); the MC error band from b of `data_mc/` reads it

Caches of `true_bucket` (read again by `errors` and `figures`, which raise when their stamp `true_bucket_inputs.json` (calibration CSV md5, store files of the listed runs, trace lists, Step 1 fits) differs from the current inputs; rerun `true_bucket` to rebuild; b of AD config 2.1 before s²):

| File | What | Step |
|---|---|---|
| `ad_term.npz` | end-of-spill probes per AD config: b-free cable round-trip transfer from the listed traces | 2 |
| `end_of_spill.npz` | mean trace after the last bucket per AD config: the short reflection is fitted on it | 2 |
| `corrected_histograms.npz` | per-bucket histograms of the reflection-corrected traces per segment: input of the forward fit | 2 |
| `true_bucket_fits.pkl` | 1 MΩ kernel H, taps and group fits | 4-5 |

## Changing the extraction

- Segments and time chunks: in `calibration/` (registry `calibration/lib/event_timestamps_run{1,2}.py`), then rerun the README loop from `calibration/calibration` (`trace_fits` can be skipped: the new CSV changes the caches, the bias correction and s²); names and colours: `common/segments.py`
- Traces: a new trace store needs its own trace lists (`config.TRACE_LIST`), then `trace_fits` onward; a trace sample interval other than `ad_trace.SAMPLE_NS` stops `trace_fits`
- AD configs (dates, scope input): `AD_CONFIGS`, `AD_TERMINATION` in `common/ad_configs.py`
- Fit window, b conditions, s² configs: `AD_FWD_N`, `AD_B_COND`, `AD_B_S2_CONFIGS` in `lib/ad_response.py`; s² tune: `s2_tune` in `lib/extraction.py`; error variants: `TB_*` constants in `lib/extraction.py`, Setup cell of `errors.ipynb`
