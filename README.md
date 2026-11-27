# SBND BNB Timing

Code of the SBND timing tech note (SBN-doc-XXXXX, TODO), Secs. 6-8: the RWM calibration of the SBND BNB bucket timing, the true bucket b from the raw RWM traces, and the SBND data / MC comparison. Every result figure and table of these sections is made here; the inputs are on Fermilab storage.

| Folder | Tech note | What |
|---|---|---|
| `calibration/` | Sec. 6 "RWM Calibration", App. "Time Chunks" | ntuple → calibration CSV per run (bucket positions, period, σ, σR − σL per time chunk), segments |
| `true_bucket/` | Sec. 7 "True Bucket Extraction from Raw RWM Traces", App. "True Bucket Extraction per Segment" | raw RWM traces → true bucket b per segment + errors; SBND vs raw AD |
| `data_mc/` | Sec. 8 "SBND Data/MC Comparison", Apps. "Bias Correction Variables / Blocks" | data and MC prepared, compared per segment, Data/MC bias correction |
| `common/` | | shared by the three: segment names and colours, figure style, AD configs |
| `config.py` | | the input paths: the only file to edit |

Each folder has its own README: layout, outputs, how to change the method.

## Setup

1. Python 3.10: `pip install -r requirements.txt`
2. Copy the inputs (below) from Fermilab, untar the trace stores
3. Edit `config.py`, "Set these paths": `NTUPLE`, `MC_TREE`, `AD_STORE`; outputs go to `OUT_DIR` (default `output/` in the repo)

## Inputs

`/pnfs/sbnd/persistent/users/lnguyen/RWM_Calibration/`:

| File | What | `config.py` | md5 |
|---|---|---|---|
| `run1_timing_calib_ntuple.root` | Run 1 data ntuple (`TimingCalibAna` module v2, tree `timingcalib/timingCalibTree`, 1.7 GB) | `NTUPLE[1]` | `ee97140b68395c09360ca5ece60dff20` |
| `run2_timing_calib_ntuple.root` | Run 2 data ntuple (1.3 GB) | `NTUPLE[2]` | `85b9ce86b14592f0d08889a36c015225` |
| `mc_v2_tempvisfix.root` | MC ntuple (module v2 on the Gen2 central-value MC, temporary visible-light fix, 2026-10-22) | `MC_TREE` | `2056c837d1d5ff94b9727a909995e0ba` |
| `run1_rwm_traces.tar` | Run 1 raw RWM trace store (122 files, 17 MB); `tar -xf` → `run1_rwm_traces/` | `AD_STORE[1]` | `2d9e7ea3e666b0c9f032e629f15a4005` |
| `run2_rwm_traces.tar` | Run 2 raw RWM trace store (532 files, 88 MB); `tar -xf` → `run2_rwm_traces/` | `AD_STORE[2]` | `89a42ff9b8e71f43f2d966c4cd594a8a` |

Shipped products (the tech note results), to run one section without the ones before it: point the `config.py` product paths to them.

| File | What | `config.py` | md5 |
|---|---|---|---|
| `run1_calibration.csv`, `run2_calibration.csv` | calibration CSVs (`calibration.ipynb` output) | `CALIB_CSV` | `453ec593118348123679625110a22eda`, `4df0b9da6c8441507e68dcb96362e6b0` |
| `true_bucket_density.npz` | true bucket b per segment (`true_bucket.ipynb` output) | `TRUE_BUCKET` | `0b42b67db25a28bd40d39e91df019cdc` |
| `true_bucket_variants.npz` | b of every error variant (`errors.ipynb` output) | `TRUE_BUCKET_VARIANTS` | `cb2799c801445d4937144d12df84dbc2` |

- Every notebook prints the paths it uses (`config.show`) and warns when a product's md5 differs from the shipped one
- The inputs are never written to

## Run

From the repo root, in this order (each notebook reads the outputs of the ones before it):

```bash
for nb in calibration/calibration calibration/segmentation calibration/overview calibration/apply_calibration \
          true_bucket/trace_fits true_bucket/true_bucket true_bucket/errors true_bucket/results true_bucket/figures true_bucket/sbnd_vs_ad \
          data_mc/prepare_data_mc data_mc/bias_correction; do
    jupyter nbconvert --to notebook --execute --ExecutePreprocessor.timeout=-1 $nb.ipynb --output-dir output/executed/$(dirname $nb)
done
```

RUN_TABLE

- `true_bucket/fetch_traces.ipynb` (optional, not in the loop): rebuilds the raw-trace store from IFBeam (Fermilab network), writing only missing keys

## Tech note figures and tables

TN_MAP

How-to figures and tables of the method sections (not results) are made by tech note scripts, not by this repo: Sec. 6 calibration steps (`chunkfit_step*`), Tab. chunk_stats, App. "Timeline", Sec. 7 inputs (`ad_full_trace`, `ad_scope_settings`, Tabs. scope settings, trace periods, R_AD parts).

## TODO

- **Incomplete production:** The data processed for the tech note had failed jobs, so about 2 % of entries are missing.
- **Production Run 2A:** Data from 31-Oct-2025 to 24-Jan-2026 (runs 19683–19854) are not processed yet. They need to be calibrated and segmented once processed.
- **Next production release:** This calibration is for release `v10_14_02_10`. Remake it for the next production release.
- **Unmatched beam-related MC slices:** dropped (Sec. 8 Step U1); they fail the truth match, so they have no t_b.
- **`gen2vtx`:** the MC ntuple has no `gen2vtx`; Step M2 misses the smearing of the flight from the flux window to the TPC front face.
