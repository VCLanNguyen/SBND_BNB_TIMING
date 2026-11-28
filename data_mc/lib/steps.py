"""Steps of the tech note Sec. "How to Prepare Data and MC", one function per step.

- Preselection (data and MC): `preselection`; spill window: data `data_core` (81 core buckets), MC `mc_spill` (generator spill, cut on T before M2)
- Truth-matched slices: M1 `m1_match`, M2 `m2_true_bucket`, M3 `tdc_box`
- Unmatched slices: U1 `u1_cosmic` (f_cos = 1), U2 `tdc_box` (own seed)
- Data and MC: C1 `c1_fit` (Gaussian + flat inside ± `CORE_N` σ, fitted mean subtracted), C2 `c2_fold` (modulo P into [−P/2, P/2))
- `mc_with_b`: the MC of `prepare` with another b (same random numbers), for the true bucket error band
"""
import numpy as np
from scipy.optimize import curve_fit

PRESELECTION = dict(nu_score=0.5, bfm_score=0.02)          # > value
AV = dict(x=200.0, y=200.0, z=(0.0, 500.0))                # active volume [cm]: |x| < x, |y| < y, z inside (reco vertex)
N_CORE_BUCKETS = 81                                        # core buckets k = 0 … 80 per spill
MC_P = 18.936                                              # MC generator bucket spacing [ns]
C_CM_PER_NS = 29.9792458
COSMIC_FRAC_MIN = 1.0                                      # U1: unmatched cosmic slice = f_cos = 1 (all deposited energy from cosmics)
TDC_BOX = 1.0                                              # TDC box width [ns]: whole-ns RWM timestamp → U(−½, ½) ns
SEED_B, SEED_BOX, SEED_COSMIC_BOX = 2, 11, 12              # random numbers: t_b' draws, TDC box of the truth-matched / unmatched cosmic slices
CORE_N = 2.5                                               # C1 fit window ± this × σ
BIN_W = 0.5                                                # C1 fit bins ≈ this [ns], whole number per P


def preselection(s):
    """Pass flag per slice: ν score, BFM score, reco vertex in `AV`."""
    return ((s['nu_score'] > PRESELECTION['nu_score']).values & (s['bfm_score'] > PRESELECTION['bfm_score']).values
            & (s['nu_vtx_x'].abs() < AV['x']).values & (s['nu_vtx_y'].abs() < AV['y']).values
            & (s['nu_vtx_z'] > AV['z'][0]).values & (s['nu_vtx_z'] < AV['z'][1]).values)


def data_core(d, seg_number):
    """Data entries of the segment inside the spill window of the 81 core buckets (in spill, bucket index 0 … 80; edge buckets left out)."""
    b = d['bucket_index'].values
    return ((d['segment'] == seg_number).fillna(False).values & (d['calib_status'] == 'in_spill').values
            & (b >= 0) & (b < N_CORE_BUCKETS))


def T_reco(s):
    """Reco time T at the TPC front face [ns]: OpFlashT0Corrected − NuToFCharge."""
    return (s['opflash_t0_corrected_ns'] - s['nu_tof_charge_ns']).values


def t_proton(s):
    """True proton time t_b of truth-matched slices [ns]: true ν time − `mc_time_offset_ns` − z_true / c (no `gen2vtx` in the MC tree)."""
    return (s['true_nu_time_ns'] - s['mc_time_offset_ns'] - s['true_nu_vtx_z'] / C_CM_PER_NS).values


def mc_spill(matched):
    """Generator spill of the truth-matched slices (all, before the preselection) → (comb phase c, lo, hi): window of T from the first − P/2
    to the last + P/2 generator bucket (spacing `MC_P`), shifted by median(T − t_b)."""
    t_p = t_proton(matched)
    c = np.angle(np.mean(np.exp(2j * np.pi * t_p / MC_P))) * MC_P / (2 * np.pi)
    n = np.round((t_p - c) / MC_P)
    lo, hi = c + np.median(T_reco(matched) - t_p) + MC_P * (np.array([n.min(), n.max()]) + [-0.5, 0.5])
    return c, lo, hi


def mc_preselected(mc):
    """Preselected MC slices in the generator spill → (truth-matched, unmatched, comb phase c); unmatched: corrected flash time set."""
    m = mc[mc['matched'].values].reset_index(drop=True)
    c, lo, hi = mc_spill(m)
    u = mc[~mc['matched'].values & (mc['opflash_t0_corrected_ns'].values > -9000)].reset_index(drop=True)
    sel = lambda s: s[preselection(s) & (T_reco(s) >= lo) & (T_reco(s) < hi)].reset_index(drop=True)
    return sel(m), sel(u), c


def m1_match(m):
    """M1: reco time T paired with the true proton time t_b of each truth-matched slice → (T, t_b)."""
    return T_reco(m), t_proton(m)


def m2_true_bucket(n, tt, ff, seed=SEED_B):
    """M2: t_b' per slice, one draw from b (grid tt, density ff): inverse CDF at a uniform v (bin-edge linear); the same `seed` in every segment
    (the slices are the same MC slices, so the draws repeat across segments)."""
    rng = np.random.default_rng(seed)
    rng.random(n)   # first n uniforms skipped: keeps the random numbers of the tech note results
    v = rng.random(n)
    h = tt[1] - tt[0]
    c = np.concatenate([[0], np.cumsum(ff)])
    return np.interp(v, c / c[-1], np.r_[tt[0] - h / 2, tt + h / 2])


def tdc_box(n, seed=SEED_BOX):
    """M3 / U2: δ_TDC per slice, one uniform draw in ± `TDC_BOX` / 2."""
    return (np.random.default_rng(seed).random(n) - 0.5) * TDC_BOX


def u1_cosmic(u):
    """U1: unmatched cosmic slice flag, f_cos = visEcosmic / visEinslc = 1 (`COSMIC_FRAC_MIN`; else unmatched beam-related, dropped)."""
    return u['tmatch_cosmic_frac'].values >= COSMIC_FRAC_MIN


def c2_fold(t, P):
    """C2: t modulo P into [−P/2, P/2)."""
    return (t + P / 2) % P - P / 2


def fit_bins(P):
    """C1 fit bins on [−P/2, P/2]: ≈ `BIN_W` ns, whole number per P → edges."""
    return np.linspace(-P / 2, P / 2, int(round(P / BIN_W)) + 1)


def c1_fit(t, P, ref=0.0, n_iter=5):
    """C1: Gaussian + flat fitted inside ± `CORE_N` σ of the peak, iterated from the mean ref (σ start 1.5 ns), on t − ref folded at P →
    dict(mu = fitted mean, s, a, b (amplitude, flat per bin), N, w (bin width), edges)."""
    e = fit_bins(P)
    x = (e[:-1] + e[1:]) / 2
    n = np.histogram(c2_fold(t - ref, P), e)[0].astype(float)
    x0, s = 0.0, 1.5
    for _ in range(n_iter):
        m = np.abs(x - x0) < CORE_N * s
        (a, x0, s, b), _ = curve_fit(lambda t_, a_, mu, sg, b_: a_ * np.exp(-0.5 * ((t_ - mu) / sg) ** 2) + b_, x[m], n[m],
                                     p0=(n.max(), x0, s, 0), sigma=np.sqrt(np.maximum(n[m], 1)))
        s = abs(s)
    return dict(mu=ref + x0, s=s, a=a, b=b, N=len(t), w=e[1] - e[0], edges=e)


def mc_peak(t, w=0.25):
    """Mode of t in w-ns bins around its median (start of the MC C1 fit)."""
    e = np.arange(np.median(t) - 20, np.median(t) + 20 + w / 2, w)
    return e[np.argmax(np.histogram(t, e)[0])] + w / 2


def prepare(run, seg, d, m, u, comb, P, tt, ff, seg_number):
    """All steps for one segment → dict of the step outputs (`figures` input; `data_final`, `mc_final` = after C2):
    data entries `d` (`inputs.data_entries`), preselected MC `m`, `u`, `comb` (`mc_preselected`), data period P, b (tt, ff), CSV segment number."""
    p = dict(run=run, seg=seg, P=P, comb=comb, tt=tt, ff=ff)
    sel = data_core(d, seg_number) & preselection(d)
    p['data_time'] = d.loc[sel, 'calib_time_ns'].values
    p['T'], p['t_b'] = m1_match(m)                                             # M1
    p['t_b_new'] = m2_true_bucket(len(m), tt, ff)                              # M2
    p['box'] = tdc_box(len(m))                                                 # M3
    p['matched_time'] = p['T'] - p['t_b'] + p['t_b_new'] + p['box']
    p['u_T'], p['u_cf'] = T_reco(u), u['tmatch_cosmic_frac'].values
    p['u_cosmic'] = u1_cosmic(u)                                               # U1
    cos = p['u_T'][p['u_cosmic']]
    cosmic_time = cos + tdc_box(len(cos), SEED_COSMIC_BOX)                     # U2
    p['mc_time'] = np.concatenate([p['matched_time'], cosmic_time])
    p['mc_is_cosmic'] = np.r_[np.zeros(len(m), bool), np.ones(len(cosmic_time), bool)]
    p['c1_data'] = c1_fit(p['data_time'], P)                                   # C1
    p['c1_mc'] = c1_fit(p['mc_time'], P, ref=mc_peak(p['matched_time']))
    p['data_final'] = c2_fold(p['data_time'] - p['c1_data']['mu'], P)          # C2
    p['mc_final'] = c2_fold(p['mc_time'] - p['c1_mc']['mu'], P)
    return p


def mc_with_b(p, tt, ff):
    """MC Steps M2 → C2 of `prepare` (dict p) with another b (grid tt, density ff) and the same random numbers → MC times after Step C2."""
    matched = p['T'] - p['t_b'] + m2_true_bucket(len(p['T']), tt, ff) + p['box']
    t = np.concatenate([matched, p['mc_time'][p['mc_is_cosmic']]])
    return c2_fold(t - c1_fit(t, p['P'], ref=mc_peak(matched))['mu'], p['P'])
