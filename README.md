# SBND BNB Timing

Code of the SBND timing tech note (SBN-doc-XXXXX, TODO): the sections "RWM Calibration", "True Bucket Extraction from Raw RWM Traces" and "SBND Data/MC Comparison", i.e. the RWM calibration of the SBND BNB bucket timing, the true bucket b from the raw RWM traces, and the SBND data / MC comparison. Every result figure and table of these sections is made here; the inputs are on Fermilab storage. Tech note sections are named by their titles throughout.

| Folder | Tech note | What |
|---|---|---|
| `calibration/` | "RWM Calibration", App. "Run 1 and Run 2 Time Chunks" | ntuple → calibration CSV per run (bucket positions, period, σ, σR − σL per time chunk), segments |
| `true_bucket/` | "True Bucket Extraction from Raw RWM Traces", App. "True Bucket Extraction per Segment" | raw RWM traces → true bucket b per segment + errors; SBND vs raw AD |
| `data_mc/` | "SBND Data/MC Comparison", Apps. "Data/MC Bias Correction Variables", "Data/MC Bias Correction Blocks" | data and MC prepared, compared per segment, Data/MC bias correction |
| `common/` | | shared by the three: segment names and colours, time-chunk and period rules, figure style, AD configs, fit primitives, CSV writer / md5 / input stamps, the ntuple entry reader and cache, SBND data and MC samples, applying the bias correction, another section's lib on the import path |
| `config.py` | | the input paths: the only file to edit |
| `requirements.txt`, `requirements-lock.txt` | | the packages (top level, pinned) and the full environment of the tech note results (`pip freeze`) |

Each folder has its own README: layout, outputs, how to change the method.

## Setup

Linux or macOS (the notebooks set the time zone with `time.tzset`), Python 3.10, about 2 GB free under `OUT_DIR` (a full run writes 1.7 GB, of which the ntuple entry cache 0.45–0.6 GB per run) and up to 6 GB RAM for one notebook.

1. Python 3.10 environment with the requirements, used for `jupyter` below: `python3.10 -m venv .venv && source .venv/bin/activate && pip install -r requirements.txt` (exact environment of the tech note results: `requirements-lock.txt`); `jupyter kernelspec list` must show `python3` inside `.venv` (a user-level `python3` kernel of another Python would be used instead)
2. Copy the inputs (below) from Fermilab to a POSIX path (local disk or a mounted Fermilab area; `root://` URLs are not read), untar the trace stores; keep them outside the repo (`.gitignore` covers `*.root`, `*.tar`)
3. Edit `config.py`, "Set these paths": `NTUPLE`, `MC_TREE`, `AD_STORE`; outputs go to `OUT_DIR` (default `output/` in the repo); a relative path counts from the repo root

## Inputs

`/pnfs/sbnd/persistent/users/lnguyen/RWM_Calibration/`:

| File | What | `config.py` | md5 |
|---|---|---|---|
| `run1_timing_calib_ntuple.root` | Run 1 data ntuple (`TimingCalibAna` module, tree `timingcalib/timingCalibTree`, 1.7 GB) | `NTUPLE[1]` | `ee97140b68395c09360ca5ece60dff20` |
| `run2_timing_calib_ntuple.root` | Run 2 data ntuple (1.3 GB) | `NTUPLE[2]` | `85b9ce86b14592f0d08889a36c015225` |
| `mc_v2_tempvisfix.root` | MC ntuple (`TimingCalibAna` module on the Gen2 central-value MC) | `MC_TREE` | `2056c837d1d5ff94b9727a909995e0ba` |
| `run1_rwm_traces.tar` | Run 1 raw RWM trace store (122 files, 17 MB); `tar -xf` → `run1_rwm_traces/` | `AD_STORE[1]` | `2d9e7ea3e666b0c9f032e629f15a4005` |
| `run2_rwm_traces.tar` | Run 2 raw RWM trace store (532 files, 88 MB); `tar -xf` → `run2_rwm_traces/` | `AD_STORE[2]` | `89a42ff9b8e71f43f2d966c4cd594a8a` |

Shipped products (the tech note results), in the same folder, to run one section without the ones before it: point the `config.py` product paths to them, e.g.

```python
CALIB_CSV = {1: '/path/to/run1_calibration.csv', 2: '/path/to/run2_calibration.csv'}
TRUE_BUCKET = '/path/to/true_bucket_density.npz'
TRUE_BUCKET_VARIANTS = '/path/to/true_bucket_variants.npz'
```

| File | What | `config.py` | md5 |
|---|---|---|---|
| `run1_calibration.csv`, `run2_calibration.csv` | calibration CSVs (`calibration.ipynb` output) | `CALIB_CSV` | `c42556d92c6baea1ea59a46df497f40d`, `75c0cc15267aa93b04d6131e8348c88c` |
| `true_bucket_density.npz` | true bucket b per segment, s² included (`errors.ipynb` output) | `TRUE_BUCKET` | `f3c0f4566234110a3ae47168ac60f6f1` |
| `true_bucket_variants.npz` | b of every error variant (`errors.ipynb` output) | `TRUE_BUCKET_VARIANTS` | `40d833252ddd1a86b21590f39b835541` |

- Every notebook prints the paths it uses (`config.show`) and warns when a product's md5 differs from the shipped one
- `TRUE_BUCKET` and `TRUE_BUCKET_VARIANTS` must come from one `errors.ipynb` run (both carry the same id; `data_mc/` raises otherwise)
- The inputs are never written to, except `AD_STORE` by the optional `true_bucket/fetch_traces` (it fills the store from IFBeam)
- `TRACE_LIST` (default: the shipped `true_bucket/inputs/traces_run{1,2}.csv`) = the traces of the true bucket extraction; a new trace store needs its own list (TODO below)

What a section needs when the sections before it were not run:

| To run | Needs |
|---|---|
| `calibration/overview` | `CALIB_CSV` (shipped copies) |
| `calibration/segmentation`, `apply_calibration` | `CALIB_CSV` (shipped copies) + `NTUPLE` (run alone, each builds the entry cache `entries/` if missing) |
| `true_bucket/trace_fits` | `AD_STORE` |
| `true_bucket/true_bucket` | `CALIB_CSV` (shipped copies) + `AD_STORE` + the `trace_fits` output |
| `true_bucket/errors` | `AD_STORE`, `CALIB_CSV`, `NTUPLE`, `MC_TREE` + the `trace_fits` and `true_bucket` outputs (not shipped: run them first) + the `data_mc/bias_correction` outputs (run first: the s² tune uses the data correction) |
| `true_bucket/results` | `CALIB_CSV`, `NTUPLE`, `MC_TREE` + the `errors` outputs and the `data_mc/bias_correction` outputs they were tuned with |
| `true_bucket/figures` | `AD_STORE`, `CALIB_CSV`, `NTUPLE`, `MC_TREE` + the `trace_fits`, `true_bucket` and `errors` outputs (`true_bucket.csv`: s²) and the `data_mc/bias_correction` outputs |
| `true_bucket/sbnd_vs_ad` | `AD_STORE`, `CALIB_CSV` + the `trace_fits` output |
| `data_mc/bias_correction` | `CALIB_CSV` (shipped copies) + `NTUPLE`, `MC_TREE` |
| `data_mc/prepare_data_mc`, `comparison_corrected` | `CALIB_CSV`, `TRUE_BUCKET`, `TRUE_BUCKET_VARIANTS` (shipped copies) + `NTUPLE`, `MC_TREE`; `comparison_corrected`: + the `bias_correction` outputs |

## Run

From the repo root, in the environment of Setup, in this order (each notebook reads the outputs of the ones before it; `data_mc/bias_correction` needs no true bucket and runs before `true_bucket/errors`, whose s² tune uses the data correction); the loop stops at the first notebook that fails. A notebook runs from its own folder (nbconvert and Jupyter do this; its Setup checks it and puts `..` and `lib` on the import path; in VS Code set the notebook root to the notebook's folder):

```bash
OUT=$(python -c 'import config; print(config.OUT_DIR)')
for nb in calibration/calibration calibration/segmentation calibration/overview calibration/apply_calibration \
          true_bucket/trace_fits true_bucket/true_bucket data_mc/bias_correction true_bucket/errors true_bucket/results true_bucket/figures \
          true_bucket/sbnd_vs_ad data_mc/prepare_data_mc data_mc/comparison_corrected; do
    jupyter nbconvert --to notebook --execute --ExecutePreprocessor.timeout=-1 "$nb.ipynb" --output-dir "$OUT/executed/$(dirname $nb)" \
        || { echo "FAILED: $nb"; break; }
done
```

Measured on a laptop (Python 3.10, 15 GB RAM), fresh clone, empty `OUT_DIR`, ~75 min in total:

| Notebook | Time | Peak RAM | Writes (under `OUT_DIR`) |
|---|---|---|---|
| `calibration/calibration` | 1.6 min | 3.4 GB | `calibration/run{1,2}/sbnd_fine_calibration.csv`; `entries/run{1,2}/entries.npz` (ntuple entry cache of every section, first built here) |
| `calibration/segmentation` | 13 s | 0.9 GB | `calibration/figures/calib_results_segments_run{1,2}.png`, `calibration/tables/*.tex`; run alone, the entry cache `entries/run{1,2}/` if missing |
| `calibration/overview` | 8 s | 0.3 GB | `calibration/figures/calib_results_overview.png` |
| `calibration/apply_calibration` | 19 s | 2.2 GB | nothing (demonstration, one run: `RUN` in its Setup, 1 by default); run alone, the entry cache `entries/run<RUN>/` if missing |
| `true_bucket/trace_fits` | 3.8 min | 1.4 GB | `true_bucket/run{1,2}/trace_fits.csv`, `trace_buckets.npz` + their stamp `trace_fits.json` |
| `true_bucket/true_bucket` | 9.8 min | 2.1 GB | caches (b before s²) + their input stamp `true_bucket_inputs.json` |
| `data_mc/bias_correction` | 4.5 min | 5.7 GB | `data_mc/run{1,2}/data_entries.pkl` (applied calibration, first built here), `data_mc/bias_correction/*`, `data_mc/figures/slice_corr_*.png` |
| `true_bucket/errors` | 47 min | 4.6 GB | s² tune (data and MC ntuples, preselection and data bias correction of `data_mc/`) → `true_bucket/true_bucket.csv`, `true_bucket_cov.npz`, `true_bucket_variants.npz`, `true_bucket_density.npz`, written at the end, then their stamp `errors_inputs.json` (progress: `errors_progress.log`) |
| `true_bucket/results` | 4 s | 0.2 GB | `true_bucket/figures/ad_results.png`, `true_bucket/tables/*.tex` |
| `true_bucket/figures` | 1.9 min | 2.3 GB | `true_bucket/figures/ad_*.png` |
| `true_bucket/sbnd_vs_ad` | 12 s | 0.3 GB | `true_bucket/figures/results_sbnd_vs_ad_*.png`, `true_bucket/tables/table_results_sbnd_vs_ad.tex` |
| `data_mc/prepare_data_mc` | 2.0 min | 5.4 GB | `data_mc/figures/results_mc_build_*.png`, `results_data_mc_run{1,2}.png` |
| `data_mc/comparison_corrected` | 3.0 min | 5.5 GB | `data_mc/figures/results_data_mc_corr_run{1,2}.png` |

- `true_bucket/fetch_traces.ipynb` (optional, not in the loop): rebuilds the raw-trace store from IFBeam (Fermilab network), writing only missing keys
- Caches and products carry a stamp of their inputs (a `.json` next to them, removed before and written after them) and are rebuilt, or refused with the notebook to rerun, when an input changes:
  - `entries/run{1,2}/entries.*` (ntuple entry cache) and `data_mc/run{1,2}/data_entries.*` (applied calibration): rebuilt
  - `true_bucket/run{1,2}/trace_fits.*` (Step 1), `true_bucket/{ad_term,end_of_spill,corrected_histograms}.npz` + `true_bucket_fits.pkl` (`true_bucket_inputs.json`), `data_mc/bias_correction/*` (`*_inputs.json`): refused
  - the `errors` products (`errors_inputs.json`: the caches, calibration CSVs, ntuples, MC ntuple and data bias correction of the s² tune): refused by `results`, `figures` (which also checks the caches against the current inputs) and `data_mc/` when one of these changed; `data_mc/` checks this only for a repo-made `TRUE_BUCKET` (stamp next to it), for the shipped copies only that `TRUE_BUCKET` and `TRUE_BUCKET_VARIANTS` belong together
- The stamps do not cover the code: after editing a library, delete `OUT_DIR/entries/` and `OUT_DIR/data_mc/run{1,2}/data_entries.*` (the only caches reused when their stamp matches; every other output is rewritten by its notebook), then rerun the loop from the first notebook that uses the library (or delete `OUT_DIR` and rerun the whole loop)
- A new calibration CSV or bias correction needs `true_bucket/errors` again (s² tune), then `true_bucket/results`, `true_bucket/figures` and `data_mc/`
- Producing notebooks (`calibration`, `errors`) check the md5 of what they wrote against the shipped products, and warn when it is not the product path of `config.py` (the later notebooks read that one)

## Tech note figures and tables

Outputs under `OUT_DIR` (default `output/`); the executed notebooks go to `OUT_DIR/executed/` with the README loop.

| Tech note | Notebook | Output |
|---|---|---|
| "Calibration Results": Fig. calib_results_overview | `calibration/overview` | `calibration/figures/calib_results_overview.png` |
| "Segmentation by Bunch Width": Figs. calib_results_run{1,2}, Tabs. segments, no_segment | `calibration/segmentation` | `calibration/figures/calib_results_segments_run{1,2}.png`, `calibration/tables/tables_segments.tex` |
| App. "Run 1 and Run 2 Time Chunks" | `calibration/segmentation` | `calibration/tables/appendix_chunks.tex` |
| "Extraction Steps" figures, App. "True Bucket Extraction per Segment" figures | `true_bucket/figures` | `true_bucket/figures/ad_step*.png`, `ad_app_*.png` |
| "Extraction Results": Fig. ad_results, Tab. ad_results | `true_bucket/results` | `true_bucket/figures/ad_results.png`, `true_bucket/tables/table_ad_results.tex` |
| App. "True Bucket Extraction per Segment": Tab. ad_errors_rms | `true_bucket/results` | `true_bucket/tables/tables_ad_errors.tex` |
| "SBND Data and Raw RWM Traces Comparison": Figs. results_sbnd_vs_ad_*, Tab. results_sbnd_vs_ad | `true_bucket/sbnd_vs_ad` | `true_bucket/figures/results_sbnd_vs_ad_*.png`, `true_bucket/tables/table_results_sbnd_vs_ad.tex` |
| "How to Prepare Data and MC": step figures | `data_mc/prepare_data_mc` | `data_mc/figures/results_mc_build_*.png` |
| "Comparison as Shipped in Production" | `data_mc/prepare_data_mc` | `data_mc/figures/results_data_mc_run{1,2}.png` |
| "Data/MC Bias Correction", Apps. "Data/MC Bias Correction Variables", "Data/MC Bias Correction Blocks" | `data_mc/bias_correction` | `data_mc/figures/slice_corr_*.png` |
| "Comparison with Data/MC Bias Correction" | `data_mc/comparison_corrected` | `data_mc/figures/results_data_mc_corr_run{1,2}.png` |

How-to figures and tables of the method sections (not results) are made by tech note scripts, not by this repo: the calibration steps (`chunkfit_step*`), Tab. chunk_stats, App. "Run 1 and Run 2 Timeline", the inputs of the true bucket extraction (`ad_full_trace`, `ad_scope_settings`, Tabs. scope settings, trace periods, R_AD parts).

## TODO

- **Incomplete production:** The data processed for the tech note had failed jobs, so about 2 % of entries are missing.
- **Production Run 2A:** Data from 31-Oct-2025 to 23-Jan-2026 (runs 19683–19854; the processed Run 2 data start 24-Jan-2026) are not processed yet. They need to be calibrated and segmented once processed: the Run 2 registry covers runs 19857-20219 only (`COVERED_RUNS`), so `calibration.ipynb` stops on other runs until the registry has their beam conditions and segment windows.
- **Next production release:** This calibration is for release `v10_14_02_10`. Remake it for the next production release.
- **Trace list:** `true_bucket/inputs/traces_run{1,2}.csv` lists the traces of the extraction and their order (the order sets the bootstrap); `config.TRACE_LIST` points to them. A new trace store needs a new list, same columns: `run`, `event` (SBND event, −1 = time-sampled trace), `ts_ns` (event or query time), `status` (1 = IFBeam record), `fit_row` (Step 1 fit order, −1 = not fitted); the shipped lists are the traces matched to the SBND entries of the processed runs plus a time-sampled grid, as stored.
- **Unmatched beam-related MC slices:** dropped ("How to Prepare Data and MC" Step U1); they fail the truth match, so they have no t_b.
- **`gen2vtx`:** the MC ntuple has no `gen2vtx`; Step M2 misses the smearing of the flight from the flux window to the TPC front face.
