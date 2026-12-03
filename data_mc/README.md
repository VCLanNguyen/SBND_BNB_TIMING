# SBND Data/MC Comparison

Code for the tech note section "SBND Data/MC Comparison" of [SBN-doc-50434](https://sbn-docdb.fnal.gov/cgi-bin/sso/ShowDocument?docid=50434).

Run the notebooks in the order below.

## `bias_correction`

Tech note section "Data/MC Bias Correction" and Apps. "Data/MC Bias Correction Variables" and "Data/MC Bias Correction Blocks". Fits the data and MC corrections of the slice time.

Run it after the `calibration/*` notebooks and before `true_bucket/errors`. It does not need the true bucket.

- **Time:** 4.6 min, 5.9 GB RAM
- **Inputs:** the data ntuples `DATA_NTUPLE`, the calibration CSVs `CALIB_CSV` from `calibration/calibration`, and the MC ntuple, made with the [`TimingCalibAna`](https://github.com/SBNSoftware/sbndcode/tree/lnguyen/timing_calibration_module/sbndcode/TimingCalib) module on the Gen2 central-value MC, set in `config.py` as `MC_NTUPLE`:

  | File | `config.py` | md5 |
  |---|---|---|
  | `mc_timing_calib_ntuple.root` | `MC_NTUPLE` | `2056c837d1d5ff94b9727a909995e0ba` |
- **Outputs** in `OUT_DIR/data_mc/`:
  - `run{1,2}/data_entries.pkl`: data entries with the calibration applied
  - `bias_correction/data_bias_correction.csv`, `mc_bias_correction.csv`: the corrections. `true_bucket/errors` reads the data one. The `example_notebook/` notebooks read them, or the shipped copies:

    | File | Shipped copy | md5 |
    |---|---|---|
    | `bias_correction/data_bias_correction.csv` | `data_bias_correction.csv` | `411e3dc4ac16885c093cb3b846f2b9f9` |
    | `bias_correction/mc_bias_correction.csv` | `mc_bias_correction.csv` | `54dbaa37909a18f4a9effe0060ff5184` |
  - `bias_correction/variables.npz`: per-slice values of every variable
  - `figures/slice_corr_*.png`: the section and appendix figures
- **Reruns:** after editing library code, delete `OUT_DIR` and rerun all notebooks.
- **To change:** preselection, active volume and core window: `PRESELECTION`, `AV`, `CORE_N` in `common/samples.py`. The s² tune of `true_bucket/errors` uses them too, so rerun `data_mc/bias_correction`, `true_bucket/errors`, `true_bucket/results`, `true_bucket/figures`, `data_mc/prepare_data_mc` and `data_mc/comparison_corrected`.

### Data entries

| Column | Meaning |
|---|---|
| `run`, `subrun`, `event`, `slice_id` | entry key |
| `calib_chunk`, `calib_status`, `calib_bucket`, `calib_bucket_pos_ns`, `calib_time_ns` | applied calibration |
| `segment`, `bucket_index` | segment, bucket k = 0 to 80, edges −2, −1, 81, 82 |
| `nu_score`, `bfm_score`, `nu_vtx_x`, `nu_vtx_y`, `nu_vtx_z` | preselection variables |
| `particle_prop_time_ns`, `photon_prop_time_ns`, `bfm_flash_*`, `bfm_charge_total`, `bfm_charge_center_x`, `bfm_charge_width_x`, `flash_tpc` | correction variables, with `nu_vtx_*` |
| `bfm_charge_center_y`, `bfm_charge_center_z`, `bfm_charge_width_y`, `bfm_charge_width_z`, `bfm_chi2` | distributions only |

### Correction CSV

| Column | Meaning |
|---|---|
| `kind` | `block` or `offset` row |
| `block` | tech note Block − 1 |
| `u`, `v`, `u_log`, `v_log` | block variables, `v` empty for a 1D curve, True = log₁₀ |
| `grp`, `x_lo`, `x_hi` | flash TPC, \|vertex x\| band [cm] |
| `uc`, `vc`, `x0`, `n` | cell centre, shift [ns], slices |
| `seg`, `offset`, `err` | offset rows: run and segment, offset and its error [ns] |

The shift of a slice is the sum over blocks plus the offset of its segment and flash TPC.

## STOP: run the `true_bucket/*` notebooks before `prepare_data_mc`

Skip if already done. `prepare_data_mc` and `comparison_corrected` use b from `true_bucket/errors`.

## `prepare_data_mc`

Tech note sections "How to Prepare Data and MC" and "Comparison as Shipped in Production". Prepares data and MC, then compares them per segment.

- **Time:** 2.1 min, 5.5 GB RAM
- **Inputs:** `DATA_NTUPLE`, `MC_NTUPLE`, `CALIB_CSV`, and b with its error variants from `true_bucket/errors`, set in `config.py` as `TRUE_BUCKET` and `TRUE_BUCKET_VARIANTS`. Both must come from the same `errors` run.
- **Outputs** in `OUT_DIR/data_mc/`:
  - `figures/results_mc_build_<step>.png`: step figures `m2`, `m3`, `u1`, `c1_data`, `c1_mc`, `c2`
  - `figures/results_data_mc_run{1,2}.png`: data vs MC per segment

## `comparison_corrected`

Tech note section "Comparison with Data/MC Bias Correction". Compares data and MC per segment with the bias correction.

- **Time:** 3.1 min, 5.5 GB RAM
- **Inputs:** as `prepare_data_mc`, and the `bias_correction` outputs.
- **Outputs** in `OUT_DIR/data_mc/`:
  - `figures/results_data_mc_corr_run{1,2}.png`: data vs MC per segment with the bias correction

## Library

| File in `lib/` | Does |
|---|---|
| `inputs.py` | paths, b and its error variants |
| `steps.py` | one function per preparation step |
| `figures.py` | step figures |
| `comparison.py` | data vs MC per segment, MC error band from b |
| `bias_correction_fit.py` | bias correction fit |
| `bias_figures.py` | bias correction figures |
