"""AD configs of the raw RWM traces (tech note Sec. "AD Hardware"): time spans and scope-input termination, used by the true bucket extraction
(`true_bucket/`) and by the SBND vs raw AD comparison."""
import numpy as np
import pandas as pd

AD_CONFIGS = {                     # AD configs (lasting amplitude steps or a scope-input change in the traces)
    '1.1': ('2025-01-01', '2025-04-07 18:00'),        # amplitude ~110-125 (Before Rotation A-C, Rotation)
    '1.2': ('2025-04-07 18:00', '2025-05-12 17:00'),  # ~165, clipped (no traces used)
    '1.3': ('2025-05-12 17:00', '2025-10-01'),        # ~65-70 (After Rotation)
    '2.1': ('2025-10-01', '2026-05-15'),              # ~60-65 (Wide, Normal A, Narrow)
    '2.2': ('2026-05-15', '2027-01-01')}              # ~180 (Normal B, June 2026)
AD_TERMINATION = {'1.1': '50 Ω', '1.2': '50 Ω', '1.3': '50 Ω', '2.1': '1 MΩ', '2.2': '50 Ω'}
"""Scope input termination per AD config (per-trace scan): gain per proton (V·ns / 1e12 p, Σ area of buckets k = 1-19 ×
V/count ÷ E:TOR860) ≈ 18 in Run 1 (V/count 0.008 / 0.02 / 0.004) and June 2026 (0.008), ≈ 36 (× 2) in AD config 2.1 (0.04) = unterminated input; AD config 2.1
round trip (buckets after the end of the spill ÷ their source buckets) ≈ −0.2 … −0.33 vs ≈ −0.01 at 50 Ω; 1 MΩ → 50 Ω inside the AD gap 2026-04-27 → 06-05."""
AD_CLIPPED = ('1.2',)              # clipped AD config: no traces used


def ad_config(ts):
    """AD config name (`AD_CONFIGS`) per timestamp; '' outside every span (such traces are never used)."""
    ts = pd.to_datetime(np.atleast_1d(ts))
    out = np.full(len(ts), '', dtype=object)
    for name, (a, b) in AD_CONFIGS.items():
        out[(ts >= pd.Timestamp(a)) & (ts < pd.Timestamp(b))] = name
    return out
