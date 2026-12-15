"""Tests R1-R6 of short_period/prereg.md for the five DR4 short-period orbits around polluted 40 pc white dwarfs.
Run from the A_polluted_wd folder: python short_period/vet_short.py"""
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import brentq

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import dr4epoch as de  # noqa: E402
import search  # noqa: E402

IDS = [4068499305485306240, 591040864898749312, 4466388790929771904, 6404417771644764160, 2394366515727615104]
tb = pd.read_csv("raw/k5/two_body.csv", dtype={"source_id": "int64"}).set_index("source_id")
s40 = pd.read_csv("data/s40.csv", dtype={"source_id": "int64"}).set_index("source_id")
nm = pd.read_csv("data/noise_model.csv")
os.makedirs("short_period/out", exist_ok=True)


def s_of_G(G):
    k = int(np.clip(np.searchsorted(nm.g_hi.values, G, side="right"), 0, len(nm) - 1))
    return float(nm.s_G.values[k])


def binned_nss(ep, fl, stype):
    dc, _ = de.read_ccd(ep, mask=de.nss_mask(fl, stype), drop_sm=False)
    g = []
    for t, x in dc.groupby("transit_id"):
        wt = 1 / x.err.values ** 2
        g.append(dict(t_ns=np.sum(wt * x.t_ns) / wt.sum(), theta=np.sum(wt * x.theta) / wt.sum(),
                      w=np.sum(wt * x.w) / wt.sum(), err=1 / np.sqrt(wt.sum()), fw=x.fw.iloc[0]))
    g = pd.DataFrame(g)
    g["dt"] = (g.t_ns - de.T_REF_NS) / de.NS_PER_YR
    return g


def dchi2_orbit(d, sig, P, e, tp):
    c5 = de.wls(de.design5(d), d.w.values, sig)[3]
    p, C, _, co = de.wls(de.design_orbit(d, P, e, tp), d.w.values, sig)
    return c5 - co, p, C


rows = []
for sid in IDS:
    r = tb.loc[sid]
    S = s40.loc[sid]
    ep, fl = f"data/ep/ep_{sid}.csv", f"raw/flnss_{sid}.csv"
    if not os.path.exists(fl):
        de.fetch_nss_flags(sid, fl)
    P, e, tp = float(r.period), float(r.eccentricity), float(r.t_periastron) / 365.25
    ti = np.array([r.a_thiele_innes, r.b_thiele_innes, r.f_thiele_innes, r.g_thiele_innes], float)
    if not np.all(np.isfinite(ti)):
        ti = np.array(de.campbell_to_thiele_innes(r.semi_major_axis, r.inclination, r.pos_ascending_node,
                                                  r.arg_periastron))
    out = dict(source_id=sid, name=S.WDJ_Name, SpT=S.SpT, G=S.phot_g_mean_mag, plx=S.parallax,
               ruwe=S.ruwe, ipd_frac_multi_peak=S.ipd_frac_multi_peak, P_dr4=P, e_dr4=e,
               a0_dr4=float(r.semi_major_axis), sig_dr4=float(r.significance), rv_used=int(r.rv_used))
    # R1: reproduction with the official mask and DR4 jitter
    g = binned_nss(ep, fl, r.solution_type)
    sg = np.sqrt(g.err.values ** 2 + float(r.astrometric_jitter) ** 2)
    A5, Ao = de.design5(g), de.design_orbit(g, P, e, tp)[:, 5:]
    out["R1_chi2_free"] = de.wls(np.column_stack([A5, Ao]), g.w.values, sg)[3]
    out["R1_chi2_imposed"] = de.wls(A5, g.w.values - Ao @ ti, sg)[3]
    out["R1_chi2_none"] = de.wls(A5, g.w.values, sg)[3]
    out["R1_pass"] = bool(out["R1_chi2_imposed"] <= out["R1_chi2_free"] + stats.chi2.isf(0.05, 4))
    # our pipeline
    d, sig, _ = search.prepare(ep, s_of_G(S.phot_g_mean_mag))
    out["n_transits"] = len(d)
    dch, p, C = dchi2_orbit(d, sig, P, e, tp)
    out["R2_dchi2"], out["R2_p"] = dch, float(stats.chi2.sf(dch, 4))
    a0 = de.thiele_innes_to_campbell(*p[5:9])[0]
    rng = np.random.default_rng(sid % 2 ** 32)
    draws = [de.thiele_innes_to_campbell(*x)[0] for x in rng.multivariate_normal(p[5:9], C[5:9, 5:9], 3000)]
    out["a0_ours"], out["a0_ours_err"] = a0, float(np.std(draws))
    # R3 jackknife
    jk = []
    for b in np.array_split(np.arange(len(d)), 8):
        m = np.ones(len(d), bool)
        m[b] = False
        jk.append(dchi2_orbit(d[m].reset_index(drop=True), sig[m], P, e, tp)[0])
    out["R3_min_frac"] = float(min(jk) / dch) if dch > 0 else np.nan
    out["R3_pass"] = bool(min(jk) >= 0.5 * dch)
    # R4 scan-angle harmonics n = 2, 3
    psi = d.theta.values
    A5d = de.design5(d)
    Asc = np.column_stack([A5d, np.cos(2 * psi), np.sin(2 * psi), np.cos(3 * psi), np.sin(3 * psi)])
    dsc = de.wls(A5d, d.w.values, sig)[3] - de.wls(Asc, d.w.values, sig)[3]
    out["R4_scan_frac"] = float(dsc / dch)
    out["R4_pass"] = bool(dsc <= 0.5 * dch)
    # R5 split halves
    h = len(d) // 2
    parts = []
    for m in (slice(0, h), slice(h, None)):
        dd = d.iloc[m].reset_index(drop=True)
        pp, cc, _, _ = de.wls(de.design_orbit(dd, P, e, tp), dd.w.values, sig[m])
        parts.append((pp[5:9], cc[5:9, 5:9]))
    dv = parts[0][0] - parts[1][0]
    out["R5_p"] = float(stats.chi2.sf(float(dv @ np.linalg.solve(parts[0][1] + parts[1][1], dv)), 4))
    out["R5_pass"] = bool(out["R5_p"] > 0.0027)
    # R6 period search 1-30 d
    Pg = np.exp(np.arange(np.log(1.0), np.log(30.0), 0.0004))
    c5 = de.wls(A5d, d.w.values, sig)[3]
    best = np.full(len(Pg), np.inf)
    for i, Pp in enumerate(Pg):
        for ee in sorted({0.0, 0.3, 0.6, round(e, 3)}):
            for ph in range(8 if ee > 0 else 1):
                best[i] = min(best[i], de.wls(de.design_orbit(d, Pp, ee, ph / 8 * Pp / 365.25), d.w.values, sig)[3])
    dscan = c5 - best
    loc = np.where((dscan[1:-1] > dscan[:-2]) & (dscan[1:-1] > dscan[2:]))[0] + 1
    near = np.abs(Pg - P) / P < 0.002
    pk = loc[np.argsort(-dscan[loc])]
    out["R6_n_peaks"] = int(len(loc))
    out["R6_best_P"], out["R6_best_dchi2"] = float(Pg[pk[0]]), float(dscan[pk[0]])
    out["R6_second_P"], out["R6_second_dchi2"] = float(Pg[pk[1]]), float(dscan[pk[1]])
    out["R6_dchi2_near_DR4P"] = float(dscan[near].max())
    out["R6_rank_DR4P"] = int((dscan[loc] > dscan[near].max()).sum()) + 1
    out["R6_FAP"] = float(1 - (1 - stats.chi2.sf(dscan[pk[0]], 4)) ** len(loc))
    out["R6_pass"] = bool(out["R6_rank_DR4P"] == 1 and out["R6_FAP"] < 0.01)
    pd.DataFrame({"P_d": np.round(Pg, 6), "dchi2": np.round(dscan, 2)}).to_csv(
        f"short_period/out/scan_{sid}.csv", index=False, lineterminator="\n")
    # mass of a dark companion from our a0 (as vet.py)
    mwd = S.corrected_mass if np.isfinite(S.corrected_mass) else (S.gaia_mass if np.isfinite(S.gaia_mass) else 0.6)
    Py = P / 365.25

    def m_of(a):
        try:
            return brentq(lambda m: (Py ** 2 * (mwd + m)) ** (1 / 3) * m / (mwd + m) - a / S.parallax, 1e-7, 10) * 1047.57
        except ValueError:
            return np.nan

    out.update(m_wd=mwd, m_MJ=m_of(a0), m_MJ_lo=m_of(max(a0 - out["a0_ours_err"], 1e-6)),
               m_MJ_hi=m_of(a0 + out["a0_ours_err"]), m_MJ_dr4a0=m_of(out["a0_dr4"]))
    out["survives_R1_R6"] = bool(all(out[k] for k in ("R1_pass", "R3_pass", "R4_pass", "R5_pass", "R6_pass")))
    rows.append(out)
    print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in out.items()}, default=str), flush=True)
pd.DataFrame(rows).to_csv("short_period/out/vet_short.csv", index=False)
