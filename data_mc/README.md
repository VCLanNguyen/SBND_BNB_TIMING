# SBND Data/MC Comparison (tech note section "SBND Data/MC Comparison")

Prepares the SBND data and the MC for the timing data / MC comparison: preselection, true bucket and TDC box for the MC, both aligned to t = 0 and folded at the data period. Steps M2, M3, U1, C1 (data, MC) and C2 make one figure each (M1, U2: none). Then compares data and MC per segment, area-normalised. Then fits the Data/MC bias correction: one time shift per slice, on data and on MC separately, that removes the dependence of the slice time on the reconstructed variables.

Method: SBND timing tech note (SBN-doc-XXXXX, TODO), Secs. "How to Prepare Data and MC", "Comparison as Shipped in Production", "Data/MC Bias Correction" (+ Apps. "Data/MC Bias Correction Variables", "Data/MC Bias Correction Blocks") and "Comparison with Data/MC Bias Correction".

## Layout

```
data_mc/
  prepare_data_mc.ipynb   preselection, Steps M1–M3, U1–U2, C1–C2 → one figure per step M2, M3, U1, C1 (data, MC), C2 (tech note Figs. "Step M2" … "Step C2");
                          data vs MC per segment with the MC error band from b (tech note Sec. "Comparison as Shipped in Production")
  bias_correction.ipynb   Data/MC bias correction: variables, x0 bias, fit, before / after (tech note Sec. "Data/MC Bias Correction", its apps.);
                          needs no true bucket: runs before `true_bucket/errors.ipynb` (its s² tune uses the data correction)
  comparison_corrected.ipynb  data vs MC per segment with the correction (tech note Sec. "Comparison with Data/MC Bias Correction")
  lib/
    inputs.py             paths (`set_paths`), true bucket b + its error variants; data entries, MC slices from `common/samples.py`
    steps.py              one function per step of the tech note section, `prepare` = all steps for one segment, `mc_with_b` = the MC with another b;
                          preselection and Steps C1 / C2 from `common/samples.py`
    figures.py            one figure per step M2, M3, U1, C1 (data, MC), C2
    comparison.py         data vs MC per segment: bins, χ², MC error band from b (`b_band`), per-run figure (time series from `calibration/lib`)
    bias_correction_fit.py  bias correction: data / MC slices, x0 and x0 bias, blocks, joint fit, offsets, CSVs; variables and applying it
                          (`values`, `shift`, `corrector`) from `common/bias_correction.py` (shared with the s² tune)
    bias_figures.py       bias correction figures (tech note Sec. "Data/MC Bias Correction" and its apps.)
```

## Inputs, setup, run

Root README: data ntuples (`config.NTUPLE`), MC ntuple (`config.MC_TREE`), calibration CSVs (`config.CALIB_CSV`, from `calibration/`), true bucket b and its error variants (`config.TRUE_BUCKET`, `config.TRUE_BUCKET_VARIANTS`, from `true_bucket/`), run order, time and memory.

- The calibration is applied with the `calibration/` code (`calibration/lib` `apply_to_tree`, added to the path by `common.section_libs` from `common.samples`) on the ntuple entry cache shared by every section (`common/entries.py`, `OUT_DIR/entries/`)
- Data period P per segment = median `period` of all its fitted chunks (`samples.segment_period`); the P stored with b (`true_bucket_density.npz`, chunks with AD traces) is not used here
- `TRUE_BUCKET` and `TRUE_BUCKET_VARIANTS` must come from one `true_bucket/errors.ipynb` run: `inputs.set_paths` compares their `_dens_id`; a repo-made `TRUE_BUCKET` (its stamp `errors_inputs.json` next to it) must also have been tuned on the current calibration CSVs, ntuples, MC ntuple and data bias correction (`common.bias_correction.tune_stamp`); the shipped copies have no stamp (not checked, printed)
- The calibration CSV must be made from the ntuple in `config.NTUPLE`: `common.samples.data_entries` compares the entries per time chunk with the CSV `entries` and raises otherwise
- The MC ntuple has no `gen2vtx`: t_b uses z_true / c for the flight to the TPC front face (tech note Step M2)
- `KEY` in the Setup of `prepare_data_mc.ipynb` = segment of the step figures (tech note: Run 2 Narrow)
- Outputs go to `OUT_DIR/data_mc/`:

| Notebook | Writes |
|---|---|
| `bias_correction` | `run{1,2}/data_entries.pkl` (+ `.json` stamp; the applied calibration, first built by whichever notebook reads the data first), `bias_correction/{data,mc}_{blocks,offsets}.csv` (+ `{data,mc}_inputs.json` stamps), `bias_correction/variables.npz`, `figures/slice_corr_*.png` |
| `prepare_data_mc` | `figures/results_mc_build_*.png`, `figures/results_data_mc_run{1,2}.png` |
| `comparison_corrected` | `figures/results_data_mc_corr_run{1,2}.png` |

## Outputs

- `common.samples.data_entries(run)`: every ntuple entry with a corrected flash and a good RWM timestamp; the applied calibration is cached in `run{1,2}/data_entries.pkl`, the ntuple columns come from the entry cache

| Column | Meaning |
|---|---|
| `run`, `subrun`, `event`, `slice_id` | entry key |
| `calib_chunk`, `calib_status`, `calib_bucket`, `calib_bucket_pos_ns`, `calib_time_ns` | applied calibration (`calibration/lib` `apply_to_tree`, as `calibration/apply_calibration.ipynb`; `calib_chunk` = CSV row) |
| `segment`, `bucket_index` | CSV segment of the chunk; `calib_bucket` − `window_offset` (core buckets 0 … 80, edge −2, −1 / 81, 82) |
| `nu_score`, `bfm_score`, `nu_vtx_x`, `nu_vtx_y`, `nu_vtx_z` | preselection variables (`common.entries.PRESEL_COLS`) |
| `particle_prop_time_ns`, `photon_prop_time_ns`, `bfm_flash_pes`, `bfm_flash_center_y`, `bfm_flash_center_z`, `bfm_flash_width_y`, `bfm_flash_width_z`, `bfm_charge_total`, `bfm_charge_center_x`, `bfm_charge_width_x`, `flash_tpc` | bias correction variables (`common.entries.CORR_COLS` = the `common.bias_correction.RAW` columns not already in `PRESEL_COLS` + `flash_tpc`; the vertex columns `nu_vtx_*` are preselection and correction variables) |
| `bfm_charge_center_y`, `bfm_charge_center_z`, `bfm_charge_width_y`, `bfm_charge_width_z`, `bfm_chi2` (+ `bfm_score` above) | distributions only, not in the correction (`common.entries.PLOT_COLS`; `common.bias_correction.RAW_PLOT`) |

- `data_entries.pkl` rebuilt when the calibration CSV md5 or the ntuple (path, mtime, size) changes (`data_entries.json`); the entry cache when the ntuple or `common.entries.COLUMNS` changes (`entries.json`)
- `figures/results_mc_build_<step>.png`: `m2`, `m3`, `u1`, `c1_data`, `c1_mc`, `c2`
- `figures/results_data_mc_run{1,2}.png`: σ and σR − σL per time chunk by segment (top), data vs MC per segment (bottom): MC stat. (grey), MC error from the true bucket b (segment colour; hatched in the ratio), χ² with the statistical errors only
- `bias_correction/{data,mc}_blocks.csv`: cells of the bias correction, one row per cell

| Column | Meaning |
|---|---|
| `block` | block number 0 … 11 = tech note Block − 1 (`bias_correction_fit.STRUCTURE` order) |
| `u`, `v`, `u_log`, `v_log` | block variables (`v` empty for a 1D curve), used as log₁₀ |
| `grp`, `x_lo`, `x_hi` | flash TPC, \|vertex x\| band [cm] (`inf` = no bands) |
| `uc`, `vc`, `x0`, `n` | cell centre in u, v; shift [ns]; slices |

- `bias_correction/{data,mc}_offsets.csv`: `seg`, `grp`, `offset`, `err` = offset per segment (`run|seg`, MC `all`) and flash TPC (`grp`) and its error [ns]; shift of a slice = Σ blocks + offset (`common.bias_correction.shift`; a slice without an offset row raises)
- `bias_correction/{data,mc}_inputs.json`: the inputs each correction was fitted on (calibration CSV md5, ntuple and MC ntuple path, mtime, size), removed before and written after its CSVs; `common.bias_correction.read` raises when they differ from the current ones (or are missing) (rerun `bias_correction.ipynb`)
- `bias_correction/variables.npz` (+ `variables.json`, the same inputs): per-slice values of every variable (`data|<v>`, `mc|<v>`; `common.bias_correction.VARS` + `PLOT_VARS`), written by § 3; `bias_figures.variables_cache()` reads it to redraw the variables figures without § 2 (raises on other inputs)
- `figures/slice_corr_*.png`: x0 bias (`x0_bias`), x0 bias per variable before / after (`x0_data_mc_{before,after}`), slice time before / after (`before_after`), variables (`data_mc_{tpc,tpc_charge,pds,combined}`), blocks (`block<NN>_<u>[_<v>]`, NN = tech note Block 01 … 12 = CSV `block` + 1)
- `figures/results_data_mc_corr_run{1,2}.png`: as `results_data_mc_run{1,2}.png`, with the bias correction

## Changing the comparison

- Preselection, active volume, core window: `PRESELECTION`, `AV`, `CORE_N` in `common/samples.py`, shared with the s² tune of `true_bucket/`; `CORE_N` also sets the Step C1 fit, the bias-correction x0 window, the fine-bin core of the comparison and the segment stack fit of `calibration/segmentation` (`stacking.segment_stack_fit`)
- MC steps: `TDC_BOX`, `COSMIC_FRAC_MIN`, `SEED_*` in `lib/steps.py`; comparison binning: `REBIN_MIN`, `REBIN_FRAC` in `lib/comparison.py`
- Bias correction: `STRUCTURE`, `X_BANDS`, `N_U`, `N_V`, `N_MIN*` in `lib/bias_correction_fit.py`; its variables: `RAW`, `VARS`, `LOG` in `common/bias_correction.py` (+ the ntuple columns in `common/entries.py`)
- Then rerun `bias_correction` → `true_bucket/errors` (the s² tune uses the data correction and the preselection), `results`, `figures` → `prepare_data_mc`, `comparison_corrected` (`CORE_N`: also `calibration/segmentation`)
