# SBND BNB Timing

Code behind three sections of the SBND timing tech note, [SBN-doc-50434](https://sbn-docdb.fnal.gov/cgi-bin/sso/ShowDocument?docid=50434). Every result figure and table of these sections is made here.

| Folder | Tech note section | Does |
|---|---|---|
| `calibration/` | RWM Calibration | aligns SBND data beam spills and segments them by bunch width |
| `true_bucket/` | True Bucket Extraction from Raw RWM Traces | extracts the proton time distribution of one BNB bucket per segment from the AD raw RWM traces |
| `data_mc/` | SBND Data/MC Comparison | SBND data vs MC per segment, as shipped and with the Data/MC bias correction |
| `example_notebook/` | RWM Calibration, How to Replace the Proton Bucket, Data/MC Bias Correction | standalone step-by-step notebooks: calibration and data bias correction of one run, true bucket and MC bias correction of one MC segment |
| `common/` | | code shared by the sections |
| `config.py` | | input paths: **the only file you edit** |

Each section folder has its own README: notebooks, outputs, tech note figures and tables, and how to change the method.

## Quick start

1. Create the environment:
   ```bash
   python3.10 -m venv .venv && source .venv/bin/activate && pip install -r requirements.txt
   ```
   For the exact tech note environment, install `requirements-lock.txt` instead.
2. Copy the inputs from `/pnfs/sbnd/persistent/users/lnguyen/SBND_BNB_TIMING/` to a local disk:
   - **Ntuples:** SBND data and MC, made with the [`TimingCalibAna`](https://github.com/SBNSoftware/sbndcode/tree/lnguyen/timing_calibration_module/sbndcode/TimingCalib) module on production release `v10_14_02_10`. For another release, make new ntuples with this module.
   - **Raw RWM traces:** the AD RWM waveforms of BNB spills, fetched from IFBeam. Untar the two files.
3. In `config.py`, under "Set these paths", set `DATA_NTUPLE`, `MC_NTUPLE` and `AD_STORE`. Outputs go to `OUT_DIR`.
4. To reproduce the results, run the notebooks, each from its own folder. Each reads the outputs of the ones before it, so keep this order:
   - `calibration/`: `calibration`, `segmentation`, `overview`
   - `data_mc/`: `bias_correction`
   - `true_bucket/`: `trace_fits`, `true_bucket`, `errors`, `results`, `figures`, `sbnd_vs_ad`
   - `data_mc/`: `prepare_data_mc`, `comparison_corrected`
5. To apply the existing results, run the standalone notebooks in `example_notebook/`; set the paths in their Setup section:
   - `data_apply_calibration_and_correction`: calibration and data bias correction
   - `mc_apply_true_bucket_and_correction`: true bucket and MC bias correction
