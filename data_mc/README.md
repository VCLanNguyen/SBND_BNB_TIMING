# SBND Timing Data / MC Comparison

Prepares the SBND data and the MC for the timing data / MC comparison: preselection, true bucket and TDC box for the MC, both aligned to t = 0 and folded at the data period. Each step makes one figure. Then compares data and MC per segment, area-normalised. Then fits the Data/MC bias correction: one time shift per slice, on data and on MC separately, that removes the dependence of the slice time on the reconstructed variables.

Method: SBND timing tech note (SBN-doc-XXXXX, TODO), Secs. "How to Prepare Data and MC", "Comparison as Shipped in Production", "Data/MC Bias Correction" (+ Apps. "Bias Correction Variables", "Bias Correction Blocks") and "Comparison with Data/MC Bias Correction".

## Layout

```
data_mc/
  prepare_data_mc.ipynb   preselection, Steps M1–M3, U1–U2, C1–C2 → one figure per step (tech note Figs. "Step M2" … "Step C2");
                          data vs MC per segment (tech note Sec. "Comparison as Shipped in Production")
  bias_correction.ipynb   Data/MC bias correction: variables, x0 bias, fit, before / after (tech note Sec. "Data/MC Bias Correction", its apps.);
                          data vs MC per segment with the correction (tech note Sec. "Comparison with Data/MC Bias Correction")
lib/
  inputs.py               paths (`set_paths`), data entries (applied calibration + preselection variables, cached), MC slices, true bucket b
  steps.py                one function per step of the tech note section, `prepare` = all steps for one segment
  figures.py              one figure per step
  comparison.py           data vs MC per segment: bins, χ², per-run figure (time series from SBND_RWM_CALIBRATION `plot_helpers`)
  bias_correction.py      bias correction: variables, data / MC slices, x0 and x0 bias, blocks, joint fit, offsets, `shift`, CSVs
  bias_figures.py         bias correction figures (tech note Sec. "Data/MC Bias Correction" and its apps.)
```

## Inputs

| Input | What | Set in |
|---|---|---|
| Data ntuple, Run 1 / Run 2 | `TimingCalibAna` module v2, tree `timingcalib/timingCalibTree` (as in SBND_RWM_CALIBRATION) | `NTUPLE` |
| SBND_RWM_CALIBRATION checkout | [SBND_RWM_CALIBRATION](https://github.com/VCLanNguyen/SBND_RWM_CALIBRATION): its lib applies the calibration CSV to the ntuple (`load_raw_df`, `apply_to_tree`) | `CALIB_REPO` |
| Calibration CSV, Run 1 / Run 2 | `sbnd_fine_calibration.csv`, SBND_RWM_CALIBRATION output | `CALIB_CSV` |
| True bucket b | `true_bucket_density.npz`, [SBND_RWM_TRUE_BUCKET](https://github.com/VCLanNguyen/SBND_RWM_TRUE_BUCKET) output | `TRUE_BUCKET` |
| MC ntuple | `TimingCalibAna` module v2 on the Gen2 CV MC, with truth (ν time, dk2nu offset, slice ↔ ν match, cosmic energy fraction) | `MC_TREE` |

- Any readable path works (local or Fermilab); the inputs are never written to
- The MC ntuple has no `gen2vtx`: t_b uses z_true / c for the flight to the TPC front face (tech note Step M2)

## Data on Fermilab

`/pnfs/sbnd/persistent/users/lnguyen/RWM_Calibration/`:

| File | What | md5 |
|---|---|---|
| `run1_timing_calib_ntuple.root`, `run2_timing_calib_ntuple.root`, `run{1,2}_calibration.csv` | data ntuples and calibration CSVs | SBND_RWM_CALIBRATION README |
| `mc_v2_tempvisfix.root` | MC ntuple (module v2, temporary visible-light fix, 2026-10-22) | `2056c837d1d5ff94b9727a909995e0ba` |

## Environment

Python 3.10: `pip install -r requirements.txt`

## Run

Set the paths at the top of the Setup cell ("Set these paths"); `KEY` = segment of the figures (tech note: Run 2 Narrow). Then:

```bash
cd data_mc
jupyter nbconvert --to notebook --execute --inplace prepare_data_mc.ipynb
jupyter nbconvert --to notebook --execute --inplace bias_correction.ipynb
```

`bias_correction.ipynb` uses the same Setup paths (no `KEY`) and runs on its own.

| Notebook | Time | Peak RAM | Writes |
|---|---|---|---|
| `prepare_data_mc` | ~15 s (~40 s on the first run: builds the data entry caches) | 1.9 GB | `OUT_DIR/run{1,2}/data_entries.pkl` (+ `.json` stamp), `OUT_DIR/figures/results_mc_build_*.png`, `results_data_mc_run{1,2}.png` |
| `bias_correction` | ~5 min | 5.3 GB | `OUT_DIR/bias_correction/{data,mc}_{blocks,offsets}.csv`, `OUT_DIR/figures/slice_corr_*.png`, `results_data_mc_corr_run{1,2}.png` |

## Outputs

- `data_entries.pkl` (per run): every ntuple entry with a corrected flash and a good RWM timestamp

| Column | Meaning |
|---|---|
| `run`, `subrun`, `event`, `slice_id` | entry key |
| `calib_chunk`, `calib_status`, `calib_bucket`, `calib_bucket_pos_ns`, `calib_time_ns` | applied calibration (SBND_RWM_CALIBRATION `apply_to_tree`; `calib_chunk` = row of its fitted chunks) |
| `segment`, `bucket_index` | CSV segment of the chunk; `calib_bucket` − `window_offset` (core buckets 0 … 80, edge −2, −1 / 81, 82) |
| `nu_score`, `bfm_score`, `nu_vtx_x`, `nu_vtx_y`, `nu_vtx_z` | preselection variables, joined by the entry key |
| `particle_prop_time_ns`, `photon_prop_time_ns`, `bfm_*`, `flash_tpc` | bias correction variables (`inputs.CORR_COLS`), joined by the entry key |
| `bfm_charge_center_y`, `bfm_charge_center_z`, `bfm_charge_width_y`, `bfm_charge_width_z`, `bfm_chi2` | distributions only, not in the correction (`inputs.PLOT_COLS`), joined by the entry key |

- Rebuilt when the calibration CSV md5, the ntuple modification time or the columns change (`data_entries.json`)
- `figures/results_mc_build_<step>.png`: `m2`, `m3`, `u1`, `c1_data`, `c1_mc`, `c2`
- `figures/results_data_mc_run{1,2}.png`: σ and σR − σL per time chunk by segment (top), data vs MC per segment (bottom)
- `bias_correction/{data,mc}_blocks.csv`: cells of the bias correction, one row per cell

| Column | Meaning |
|---|---|
| `block` | block number (0 … 11, `bias_correction.STRUCTURE` order) |
| `u`, `v`, `u_log`, `v_log` | block variables (`v` empty for a 1D curve), used as log₁₀ |
| `grp`, `x_lo`, `x_hi` | flash TPC, \|vertex x\| band [cm] (`inf` = no bands) |
| `uc`, `vc`, `x0`, `n` | cell centre in u, v; shift [ns]; slices |

- `bias_correction/{data,mc}_offsets.csv`: offset per segment (`run|seg`, MC `all`) and flash TPC (`grp`) [ns]; shift of a slice = Σ blocks + offset (`bias_correction.shift`)
- `bias_correction/variables.npz`: per-slice values of every variable (`data|<v>`, `mc|<v>`; `bias_correction.VARS` + `PLOT_VARS`), written by § 3; `bias_figures.variables_cache()` reads it to redraw the variables figures without § 2
- `figures/slice_corr_*.png`: x0 bias (`x0_bias`), x0 bias per variable before / after (`x0_data_mc_{before,after}`), slice time before / after (`before_after`), variables (`data_mc_{tpc,tpc_charge,pds,combined}`), blocks (`block<NN>_<u>[_<v>]`)
- `figures/results_data_mc_corr_run{1,2}.png`: as `results_data_mc_run{1,2}.png`, with the bias correction

## TODO

- **Unmatched beam-related slices:** dropped (Step U1); they fail the truth match, so they have no t_b. To repeat in a future study.
- **`gen2vtx`:** the MC ntuple has no `gen2vtx`; Step M2 misses the smearing of the flight from the flux window to the TPC front face. To repeat in a future study.
- **MC error band from b:** not shown in the data / MC figures; to add if needed, from the SBND_RWM_TRUE_BUCKET errors.
