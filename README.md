# SBND BNB Timing

Code of the SBND timing tech note (SBN-doc-XXXXX, TODO), Secs. 6-8: the RWM calibration of the SBND BNB bucket timing, the true bucket b from the raw RWM traces, and the SBND data / MC comparison. Every result figure and table of these sections is made here; the inputs are on Fermilab storage.

| Folder | Tech note | What |
|---|---|---|
| `calibration/` | Sec. 6 "RWM Calibration", App. "Time Chunks" | ntuple → calibration CSV per run (bucket positions, period, σ, σR − σL per time chunk), segments |
| `true_bucket/` | Sec. 7 "True Bucket Extraction from Raw RWM Traces", App. "True Bucket Extraction per Segment" | raw RWM traces → true bucket b per segment + errors; SBND vs raw AD |
| `data_mc/` | Sec. 8 "SBND Data/MC Comparison", Apps. "Bias Correction Variables / Blocks" | data and MC prepared, compared per segment, Data/MC bias correction |
| `common/` | | shared by the three: segment names and colours, time-chunk and period rules, figure style, AD configs, fit primitives, CSV writer / md5 / input stamps, the ntuple entry reader and cache, SBND data and MC samples, applying the bias correction, another section's lib on the import path |
| `config.py` | | the input paths: the only file to edit |

Each folder has its own README: layout, outputs, how to change the method.

## Setup

1. Python 3.10 environment with the requirements, used for `jupyter` below: `python3.10 -m venv .venv && source .venv/bin/activate && pip install -r requirements.txt`
2. Copy the inputs (below) from Fermilab, untar the trace stores
3. Edit `config.py`, "Set these paths": `NTUPLE`, `MC_TREE`, `AD_STORE`; outputs go to `OUT_DIR` (default `output/` in the repo)

## Inputs

`/pnfs/sbnd/persistent/users/lnguyen/RWM_Calibration/`:

| File | What | `config.py` | md5 |
|---|---|---|---|
| `run1_timing_calib_ntuple.root` | Run 1 data ntuple (`TimingCalibAna` module, tree `timingcalib/timingCalibTree`, 1.7 GB) | `NTUPLE[1]` | `ee97140b68395c09360ca5ece60dff20` |
| `run2_timing_calib_ntuple.root` | Run 2 data ntuple (1.3 GB) | `NTUPLE[2]` | `85b9ce86b14592f0d08889a36c015225` |
| `mc_v2_tempvisfix.root` | MC ntuple (`TimingCalibAna` module on the Gen2 central-value MC) | `MC_TREE` | `2056c837d1d5ff94b9727a909995e0ba` |
| `run1_rwm_traces.tar` | Run 1 raw RWM trace store (122 files, 17 MB); `tar -xf` → `run1_rwm_traces/` | `AD_STORE[1]` | `2d9e7ea3e666b0c9f032e629f15a4005` |
| `run2_rwm_traces.tar` | Run 2 raw RWM trace store (532 files, 88 MB); `tar -xf` → `run2_rwm_traces/` | `AD_STORE[2]` | `89a42ff9b8e71f43f2d966c4cd594a8a` |

Shipped products (the tech note results), in the same folder, to run one section without the ones before it: point the `config.py` product paths to them.

| File | What | `config.py` | md5 |
|---|---|---|---|
| `run1_calibration.csv`, `run2_calibration.csv` | calibration CSVs (`calibration.ipynb` output) | `CALIB_CSV` | `fd22224e055cbedb71b5225cc169ca97`, `a0dd95dcdb4043549a027c2bf2b13fa1` |
| `true_bucket_density.npz` | true bucket b per segment, s² included (`errors.ipynb` output) | `TRUE_BUCKET` | `b5cc8a12cae7292185cb534a13c83257` |
| `true_bucket_variants.npz` | b of every error variant (`errors.ipynb` output) | `TRUE_BUCKET_VARIANTS` | `f8de62b1c12d4ba984a461d2b364c4fa` |

- Every notebook prints the paths it uses (`config.show`) and warns when a product's md5 differs from the shipped one
- The inputs are never written to

What a section needs when the sections before it were not run:

| To run | Needs |
|---|---|
| `calibration/segmentation`, `overview`, `apply_calibration` | `CALIB_CSV` (shipped copies) + `NTUPLE` |
| `true_bucket/`, from `trace_fits` on | `CALIB_CSV` (shipped copies) + `AD_STORE`, `NTUPLE`, `MC_TREE`, and `data_mc/bias_correction` run first (s² tune in `errors`) |
| `true_bucket/errors` | the `trace_fits` and `true_bucket` outputs (not shipped: run `true_bucket/` from `trace_fits`) + the `data_mc/bias_correction` outputs, `NTUPLE`, `MC_TREE` |
| `true_bucket/results` | `CALIB_CSV` + the `errors` outputs |
| `true_bucket/figures` | as `errors`, + the `errors` outputs |
| `true_bucket/sbnd_vs_ad` | `CALIB_CSV` + the `trace_fits` output |
| `data_mc/` | `CALIB_CSV`, `TRUE_BUCKET`, `TRUE_BUCKET_VARIANTS` (shipped copies) + `NTUPLE`, `MC_TREE` |

## Run

From the repo root, in the environment of Setup, in this order (each notebook reads the outputs of the ones before it; `data_mc/bias_correction` needs no true bucket and runs before `true_bucket/errors`, whose s² tune uses the data correction); the loop stops at the first notebook that fails. A notebook runs from its own folder (nbconvert and Jupyter do this; its Setup puts `..` and `lib` on the import path):

```bash
OUT=$(python -c 'import config; print(config.OUT_DIR)')
for nb in calibration/calibration calibration/segmentation calibration/overview calibration/apply_calibration \
          true_bucket/trace_fits true_bucket/true_bucket data_mc/bias_correction true_bucket/errors true_bucket/results true_bucket/figures \
          true_bucket/sbnd_vs_ad data_mc/prepare_data_mc data_mc/comparison_corrected; do
    jupyter nbconvert --to notebook --execute --ExecutePreprocessor.timeout=-1 $nb.ipynb --output-dir $OUT/executed/$(dirname $nb) \
        || { echo "FAILED: $nb"; break; }
done
```

Measured on a laptop (Python 3.10, 15 GB RAM), fresh clone, empty `OUT_DIR`, ~72 min in total:

| Notebook | Time | Peak RAM | Writes (under `OUT_DIR`) |
|---|---|---|---|
| `calibration/calibration` | 1.4 min | 2.2 GB | `calibration/run{1,2}/sbnd_fine_calibration.csv`; `entries/run{1,2}/entries.npz` (ntuple entry cache of every section, first built here) |
| `calibration/segmentation` | 13 s | 1.2 GB | `calibration/figures/calib_results_segments_run{1,2}.png`, `calibration/tables/*.tex` |
| `calibration/overview` | 8 s | 0.3 GB | `calibration/figures/calib_results_overview.png` |
| `calibration/apply_calibration` | 24 s | 2.7 GB | nothing (demonstration, one run: `RUN` in its Setup, 1 by default) |
| `true_bucket/trace_fits` | 3.8 min | 1.4 GB | `true_bucket/run{1,2}/trace_fits.csv`, `trace_buckets.npz` |
| `true_bucket/true_bucket` | 9.5 min | 2.1 GB | caches (b before s²) + their input stamp `true_bucket_inputs.json` |
| `data_mc/bias_correction` | 5.1 min | 5.7 GB | `data_mc/run{1,2}/data_entries.pkl` (applied calibration, first built here), `data_mc/bias_correction/*`, `data_mc/figures/slice_corr_*.png` |
| `true_bucket/errors` | 45 min | 4.5 GB | s² tune (data and MC ntuples, Sec. 8 preselection and data bias correction) → `true_bucket/true_bucket_density.npz`; `true_bucket.csv`, `true_bucket_cov.npz`, `true_bucket_variants.npz` (progress: `errors_progress.log`) |
| `true_bucket/results` | 4 s | 0.2 GB | `true_bucket/figures/ad_results.png`, `true_bucket/tables/*.tex` |
| `true_bucket/figures` | 1.8 min | 2.3 GB | `true_bucket/figures/ad_*.png` |
| `true_bucket/sbnd_vs_ad` | 11 s | 0.3 GB | `true_bucket/figures/results_sbnd_vs_ad_*.png`, `true_bucket/tables/table_results_sbnd_vs_ad.tex` |
| `data_mc/prepare_data_mc` | 1.9 min | 5.3 GB | `data_mc/figures/results_mc_build_*.png`, `results_data_mc_run{1,2}.png` |
| `data_mc/comparison_corrected` | 2.8 min | 5.3 GB | `data_mc/figures/results_data_mc_corr_run{1,2}.png` |

- `true_bucket/fetch_traces.ipynb` (optional, not in the loop): rebuilds the raw-trace store from IFBeam (Fermilab network), writing only missing keys
- Caches (entries, applied calibration, true bucket Steps 2-5, bias correction) carry a stamp of their inputs and are rebuilt, or refused, when an input changes; the stamps do not cover the code: after editing a library, delete the caches (or use a new `OUT_DIR`)
- Producing notebooks (`calibration`, `errors`) check the md5 of what they wrote against the shipped products

## Tech note figures and tables

Outputs under `OUT_DIR` (default `output/`); the executed notebooks go to `OUT_DIR/executed/` with the README loop.

| Tech note | Notebook | Output |
|---|---|---|
| Sec. 6 "Calibration Results": Fig. calib_results_overview | `calibration/overview` | `calibration/figures/calib_results_overview.png` |
| Sec. 6 "Segmentation by Bunch Width": Figs. calib_results_run{1,2}, Tabs. segments, no_segment | `calibration/segmentation` | `calibration/figures/calib_results_segments_run{1,2}.png`, `calibration/tables/tables_segments.tex` |
| App. "Run 1 and Run 2 Time Chunks" | `calibration/segmentation` | `calibration/tables/appendix_chunks.tex` |
| Sec. 7 "Extraction Steps" figures, App. "True Bucket Extraction per Segment" figures | `true_bucket/figures` | `true_bucket/figures/ad_step*.png`, `ad_app_*.png` |
| Sec. 7 "Extraction Results": Fig. ad_results, Tab. ad_results | `true_bucket/results` | `true_bucket/figures/ad_results.png`, `true_bucket/tables/table_ad_results.tex` |
| App. "True Bucket Extraction per Segment": Tab. ad_errors_rms | `true_bucket/results` | `true_bucket/tables/tables_ad_errors.tex` |
| Sec. 7 "SBND Data and Raw RWM Traces Comparison": Figs. results_sbnd_vs_ad_*, Tab. results_sbnd_vs_ad | `true_bucket/sbnd_vs_ad` | `true_bucket/figures/results_sbnd_vs_ad_*.png`, `true_bucket/tables/table_results_sbnd_vs_ad.tex` |
| Sec. 8 "How to Prepare Data and MC": step figures | `data_mc/prepare_data_mc` | `data_mc/figures/results_mc_build_*.png` |
| Sec. 8 "Comparison as Shipped in Production" | `data_mc/prepare_data_mc` | `data_mc/figures/results_data_mc_run{1,2}.png` |
| Sec. 8 "Data/MC Bias Correction", Apps. "Bias Correction Variables / Blocks" | `data_mc/bias_correction` | `data_mc/figures/slice_corr_*.png` |
| Sec. 8 "Comparison with Data/MC Bias Correction" | `data_mc/comparison_corrected` | `data_mc/figures/results_data_mc_corr_run{1,2}.png` |

How-to figures and tables of the method sections (not results) are made by tech note scripts, not by this repo: Sec. 6 calibration steps (`chunkfit_step*`), Tab. chunk_stats, App. "Timeline", Sec. 7 inputs (`ad_full_trace`, `ad_scope_settings`, Tabs. scope settings, trace periods, R_AD parts).

## TODO

- **Incomplete production:** The data processed for the tech note had failed jobs, so about 2 % of entries are missing.
- **Production Run 2A:** Data from 31-Oct-2025 to 24-Jan-2026 (runs 19683–19854) are not processed yet. They need to be calibrated and segmented once processed.
- **Next production release:** This calibration is for release `v10_14_02_10`. Remake it for the next production release.
- **Trace list:** `true_bucket/inputs/traces_run{1,2}.csv` lists the traces of the extraction and their order (the order sets the bootstrap). A new trace store needs a new list.
- **Unmatched beam-related MC slices:** dropped (Sec. 8 Step U1); they fail the truth match, so they have no t_b.
- **`gen2vtx`:** the MC ntuple has no `gen2vtx`; Step M2 misses the smearing of the flight from the flux window to the TPC front face.
