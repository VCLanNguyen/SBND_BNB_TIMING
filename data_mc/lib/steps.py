"""Steps of the tech note Sec. "How to Prepare Data and MC", one function per step.

- Preselection (data and MC): `preselection`; spill window: data `data_core` (81 core buckets), MC `mc_spill` (generator spill, cut on T before M2);
  these and Steps C1 / C2: `common/samples.py` (shared with the s² tune of `true_bucket/`)
- Truth-matched slices: M1 `m1_match`, M2 `m2_true_bucket`, M3 `tdc_box`
- Unmatched slices: U1 `u1_cosmic` (f_cos = 1), U2 `tdc_box` (own seed)
- Data and MC: C1 `c1_fit` (Gaussian + flat inside ± `CORE_N` σ, fitted mean subtracted), C2 `c2_fold` (modulo P into [−P/2, P/2))
- `prepare_segment`: `prepare` of one segment with its inputs (b, period, segment number); `mc_with_b`: the MC of `prepare` with another b (same
  random numbers), for the true bucket error band
"""
import numpy as np

import inputs
from common.samples import preselection, data_core, T_reco, t_proton, c2_fold, c1_fit, mc_peak, segment_number, segment_period
from common.segments import SEG_COLORS

COSMIC_FRAC_MIN = 1.0                                      # U1: unmatched cosmic slice = f_cos = 1 (all deposited energy from cosmics)
TDC_BOX = 1.0                                              # TDC box width [ns]: whole-ns RWM timestamp → U(−½, ½) ns
SEED_B, SEED_BOX, SEED_COSMIC_BOX = 2, 11, 12              # random numbers: t_b' draws, TDC box of the truth-matched / unmatched cosmic slices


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


def prepare(run, seg, d, m, u, comb, P, tt, ff, seg_number):
    """All steps for one segment → dict of the step outputs (`figures` input; `data_final`, `mc_final` = after C2):
    data entries `d` (`samples.data_entries`), preselected MC `m`, `u`, `comb` (`samples.mc_preselected`), data period P, b (tt, ff), CSV segment number."""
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


def prepare_segment(run, seg, d, m, u, comb):
    """`prepare` of one segment with its inputs: b (`inputs.true_bucket`), data period P (`samples.segment_period`), CSV segment number; + `color`
    (segment colour of the figures)."""
    tt, ff, _ = inputs.true_bucket(run, seg)
    p = prepare(run, seg, d, m, u, comb, segment_period(run, seg), tt, ff, segment_number(run, seg))
    p['color'] = SEG_COLORS[seg]
    return p


def mc_with_b(p, tt, ff):
    """MC Steps M2 → C2 of `prepare` (dict p) with another b (grid tt, density ff) and the same random numbers → MC times after Step C2."""
    matched = p['T'] - p['t_b'] + m2_true_bucket(len(p['T']), tt, ff) + p['box']
    t = np.concatenate([matched, p['mc_time'][p['mc_is_cosmic']]])
    return c2_fold(t - c1_fit(t, p['P'], ref=mc_peak(matched))['mu'], p['P'])
