"""Fit primitives shared by the SBND calibration (`calibration/lib/calib_fit_helpers.py`) and the RWM trace fit (`true_bucket/lib/ad_trace.py`).

- Line and Gaussian models, bucket finding on a histogram or trace (`find_dynamic_buckets`), windowed Gaussian and asymmetric Gaussian fits
- Period line terms (`line_terms`), the bucket-0 unwrap (`unwrap_bucket0`) and the fixed bucket frame over time chunks / traces (`add_window_offset`)
- `N_CORE_BUCKETS`: filled (core) buckets per spill, k = 0 … 80 (84 RF buckets, 3 empty for the notch); `EDGE_MAX_BUCKETS` edge buckets per side
- Shared fit settings of the SBND chunk fits and the RWM trace fits: `SIGMA_WINDOW`, bucket guards `MAX_POS_ERR`, `MAX_SIGMA`, `EDGE_MAX_SHIFT`
"""
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
from scipy.signal import find_peaks

N_CORE_BUCKETS = 81                 # core buckets per spill (SBND data, RWM traces)
EDGE_MAX_BUCKETS = 2                # partly filled edge buckets fitted per side of the core (SBND data, RWM traces)
SIGMA_WINDOW = 3                    # stacked buckets: σ and skewness in ±3σ (SBND chunk fits, RWM trace fits; compared chunk by chunk)
MAX_POS_ERR = 5.0                   # bucket fit guards: position error [ns] ≤ this, σ [ns] ≤ `MAX_SIGMA` (SBND data, RWM traces)
MAX_SIGMA = 5.0
EDGE_MAX_SHIFT = 0.3                # edge bucket centre within ± this × period of the period line (SBND data, RWM traces)


def linear(x, m, b):
    return m*x + b


def gaussian(x, H, a, x0, sigma):
    return H + a * np.exp(-(x - x0)**2 / (2 * sigma**2))


def asymmetric_gaussian(x, H, a, x0, sigma_left, sigma_right):
    """Gaussian with `sigma_left` below x0, `sigma_right` above."""
    sigma = np.where(x < x0, sigma_left, sigma_right)
    return H + a * np.exp(-(x - x0) ** 2 / (2 * sigma ** 2))


def find_dynamic_buckets(hist, centers, expected_n=N_CORE_BUCKETS, min_distance=9, window=8):
    """Find `expected_n` evenly spaced buckets in `hist`.
    - Height-cut search over loosening steps; median spacing merges double detections
    - Exactly `expected_n` found is kept only if evenly spaced (`_regular_spacing`), else the comb decides
    - 84 RF buckets, 81 filled: weak satellites sit just outside, so one height cut fails at the margin
    - Returns the `expected_n` contiguous comb grid points with the most counts (`_select_best_window`)
    - No gap-fill: `_require_good_buckets` raises instead
    """
    noise = np.std(hist)

    best_under = None
    over = None
    buckets = None

    for step in [0.15, 0.2, 0.3, 0.5, 0.8, 1, 1.3, 1.5, 2, 2.5, 3]:
        found, _ = find_peaks(hist, height=step*noise, distance=min_distance)
        n = len(found)
        if n == expected_n and buckets is None:
            buckets = found
        if n < expected_n:
            if best_under is None or n > best_under[0]:
                best_under = (n, found)
        else:
            # smallest over-detection: loose cuts add noise bumps (124 vs 82 real case)
            if over is None or n < over[0]:
                over = (n, found)

    if buckets is None:
        if over is not None:
            buckets = over[1]
        elif best_under is not None and best_under[0] >= 2:
            buckets = best_under[1]
        else:
            return best_under[1] if best_under is not None else np.array([], dtype=int)

    if len(buckets) < 2:
        return buckets

    # merge double detections of one peak
    spacing_guess = np.median(np.diff(centers[buckets]))
    merged = [buckets[0]]
    for p in buckets[1:]:
        if centers[p] - centers[merged[-1]] < 0.6 * spacing_guess:
            if hist[p] > hist[merged[-1]]:
                merged[-1] = p
        else:
            merged.append(p)
    buckets = np.array(merged)

    # an exact count can still be wrong: a missed bucket + a side bump (Run 2 run 20040, gaps 37 / 23 + 16 ns)
    if len(buckets) == expected_n and _regular_spacing(centers[buckets]):
        return buckets

    comb = _select_best_window(hist, centers, buckets, expected_n, window)
    if comb is not None:
        return comb

    # fallback: height-based trim
    if len(buckets) > expected_n:
        keep = np.argsort(hist[buckets])[::-1][:expected_n]
        return np.array(sorted(buckets[keep]))
    return buckets


def _regular_spacing(positions, lo=0.6, hi=1.4):
    """True if every gap between neighbouring `positions` is within [`lo`, `hi`] x the median gap."""
    gaps = np.diff(positions)
    med = np.median(gaps)
    return bool(np.all((gaps >= lo * med) & (gaps <= hi * med)))


def _select_best_window(hist, centers, buckets, expected_n, window, margin=4):
    """Comb at the median spacing, `margin` grid points past each end; the `expected_n` contiguous grid points with the most counts, or None."""
    spacing = np.median(np.diff(centers[buckets]))
    if not np.isfinite(spacing) or spacing <= 0:
        return None

    grid = centers[buckets[0]] - margin * spacing + spacing * np.arange(
        len(buckets) + 2 * margin)

    points = []
    for pos in grid:
        nbhd = np.where(np.abs(centers - pos) < 0.4 * spacing)[0]
        if len(nbhd) == 0:
            continue
        best = nbhd[np.argmax(hist[nbhd])]
        count = hist[max(0, best - window):best + window + 1].sum()
        points.append((best, count))

    if len(points) < expected_n:
        return None

    idxs = np.array([s[0] for s in points])
    counts = np.array([s[1] for s in points], dtype=float)
    window_sums = np.array([counts[i:i + expected_n].sum()
                             for i in range(len(counts) - expected_n + 1)])
    best_start = np.argmax(window_sums)
    return idxs[best_start:best_start + expected_n]


def fit_gaussian_windowed(bins_mid, hist, raw_counts, guess, window_sigma, min_window_bins=8, poisson_weight=False):
    """Gaussian fit, then refit within `window_sigma`·sigma of the center; returns (popt, pcov, mask).
    - Keeps the bucket tails / histogram edge out of the fit; full fit if < `min_window_bins`
    - Poisson weights from `raw_counts`, scaled to the density `hist`
    """
    if poisson_weight:
        nz = raw_counts > 0
        scale = np.median(hist[nz] / raw_counts[nz]) if nz.any() else 1.0
        poisson_sigma = np.sqrt(np.clip(raw_counts, 1, None)) * scale
        fit_kwargs = dict(sigma=poisson_sigma, absolute_sigma=True)
    else:
        fit_kwargs = {}
    popt0, pcov0 = curve_fit(gaussian, bins_mid, hist, p0=guess, **fit_kwargs)
    full_mask = np.ones(len(bins_mid), dtype=bool)
    if not window_sigma:
        return popt0, pcov0, full_mask

    center0, sigma0 = popt0[2], abs(popt0[3])
    mask = np.abs(bins_mid - center0) <= window_sigma * sigma0
    if mask.sum() < min_window_bins:
        return popt0, pcov0, full_mask

    try:
        w_kwargs = dict(sigma=poisson_sigma[mask], absolute_sigma=True) if poisson_weight else {}
        popt_w, pcov_w = curve_fit(gaussian, bins_mid[mask], hist[mask],
                                    p0=[guess[0], max(hist[mask]), center0, sigma0], **w_kwargs)
        return popt_w, pcov_w, mask
    except Exception:
        return popt0, pcov0, full_mask


def fit_asym_gaussian(bins_mid, hist, raw_counts, mask, sym_popt, poisson_weight=False):
    """`asymmetric_gaussian` on the sym fit's mask and units, seeded from `sym_popt`."""
    guess = [sym_popt[0], sym_popt[1], sym_popt[2], abs(sym_popt[3]), abs(sym_popt[3])]
    if poisson_weight:
        nz = raw_counts > 0
        scale = np.median(hist[nz] / raw_counts[nz]) if nz.any() else 1.0
        poisson_sigma = np.sqrt(np.clip(raw_counts[mask], 1, None)) * scale
        fit_kwargs = dict(sigma=poisson_sigma, absolute_sigma=True)
    else:
        fit_kwargs = {}
    popt, pcov = curve_fit(asymmetric_gaussian, bins_mid[mask], hist[mask], p0=guess, **fit_kwargs)
    return popt, pcov


def line_terms(popt, pcov):
    """Period-line terms of one fit (popt = (period, value at fit index 0)) → `line0`, `line0_err`, `line_cov` (cov period, line0)."""
    return {'line0': popt[1], 'line0_err': np.sqrt(pcov[1, 1]), 'line_cov': pcov[0, 1]}


def unwrap_bucket0(bucket0, period):
    """Rows in time order → (phase-continuous bucket-0 value, window offset in buckets); bucket0 = unwrapped + offset · period.
    - The 81-window can start one bucket early / late (partly filled edge buckets) → the bucket-0 value jumps by one period
    - Row to row, a jump > period / 2 = window shift; smaller = real phase step (e.g. Run 1 LLRF switch 04-23, −8.5 ns)
    - Offsets are relative to the first row's window
    """
    fp, P = np.asarray(bucket0, float), np.asarray(period, float)
    off = np.zeros(len(fp), dtype=int)
    un = fp.copy()
    for i in range(1, len(fp)):
        off[i] = int(np.rint((fp[i] - un[i - 1]) / P[i]))
        un[i] = fp[i] - off[i] * P[i]
    return un, off


def add_window_offset(df, time_col='start', good=None):
    """`window_offset` + `intercept` / `intercept_err` columns, frame fixed over the rows (`unwrap_bucket0` of `line0`, `time_col` order).
    - `window_offset`: fixed-frame bucket number of fit index 0; bucket number = fit index (or edge index) + `window_offset`; same number = same bucket in every row
    - `intercept`: period line at bucket 0 of the fixed frame = `line0` − `window_offset` · period; error from the line covariance
      (= spill position from all 81 buckets: no one-period window jumps, not pulled by a half-filled first bucket)
    - `good`: rows to unwrap over (default all); others get NA
    """
    m = np.ones(len(df), dtype=bool) if good is None else np.asarray(good, dtype=bool)
    d = df[m].sort_values(time_col)
    _, off = unwrap_bucket0(d['line0'], d['period'])
    df['window_offset'] = pd.Series(off, index=d.index).reindex(df.index).astype('Int64')
    o = df['window_offset'].astype(float)
    df['intercept'] = df['line0'] - o * df['period']
    df['intercept_err'] = np.sqrt(df['line0_err'] ** 2 + o ** 2 * df['period_err'] ** 2 - 2 * o * df['line_cov'])
    return df
