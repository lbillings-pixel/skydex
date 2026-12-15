"""Amendment 3: vetting tests K2/K3 and fit summaries for detected stars (pre-registered in docs/prereg.md).
Usage: python vet.py s40   (reads out/s40_detections.csv, out/s40_results.json; writes out/s40_vetting.csv)"""
import json
import sys

import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import minimize

import dr4epoch as de
import search

tag = sys.argv[1]
res = json.load(open(f"out/{tag}_results.json"))
T_orb, T_curv = res["T_orb"], res["T_curv"]
det = pd.read_csv(f"out/{tag}_detections.csv", dtype={"source_id": "int64"})
nm = pd.read_csv("data/noise_model.csv")
s40 = pd.read_csv(f"data/{tag}.csv", dtype={"source_id": "int64"})
GAU = 4 * np.pi ** 2  # AU^3 / (Msun yr^2)


def s_of_G(G):
    k = int(np.clip(np.searchsorted(nm.g_hi.values, G, side="right"), 0, len(nm) - 1))
    return float(nm.s_G.values[k])


def stats_for(d, sig):
    W = 1 / sig ** 2
    Y = d.w.values[:, None]
    c5 = search.chi2_many(de.design5(d), Y, W)[0]
    cc = search.chi2_many(search.design_curv(d), Y, W)[0]
    co, Pb = search.orbit_search(d, Y, W)
    return c5 - co[0], c5 - cc, Pb[0]


def polish(d, sig, P0):
    best = (np.inf, None)
    for e in (0.0, 0.2, 0.4, 0.6, 0.8):
        for ph in np.linspace(0, 1, 12, endpoint=False):
            c = de.wls(de.design_orbit(d, P0, e, ph * P0 / 365.25), d.w.values, sig)[3]
            if c < best[0]:
                best = (c, (P0, e, ph * P0 / 365.25))
    f = lambda x: de.wls(de.design_orbit(d, x[0], np.clip(x[1], 0, .95), x[2]), d.w.values, sig)[3]
    x = minimize(f, best[1], method="Nelder-Mead", options=dict(xatol=1e-7, fatol=1e-7, maxiter=8000)).x
    return x[0], float(np.clip(x[1], 0, .95)), x[2]


rows = []
for D in det.itertuples():
    sid = int(D.source_id)
    S = s40[s40.source_id == sid].iloc[0]
    d, sig, _ = search.prepare(f"data/ep/ep_{sid}.csv", s_of_G(S.phot_g_mean_mag))
    mwd = S.corrected_mass if np.isfinite(S.corrected_mass) else (S.gaia_mass if np.isfinite(S.gaia_mass) else 0.6)
    row = dict(source_id=sid, name=S.WDJ_Name, SpT=S.SpT, G=S.phot_g_mean_mag, plx=S.parallax, m_wd=mwd,
               n_transit=len(d), dorb=D.dorb, dcurv=D.dcurv, det_orb=D.det_orb, det_curv=D.det_curv,
               nss=S.nss_types, comment=S.comment, absG=S.absG, bp_rp=S.bp_rp)
    kind = "orb" if D.det_orb else "curv"
    T = T_orb if kind == "orb" else T_curv
    # K2a: block jackknife (8 equal-count time blocks)
    blocks = np.array_split(np.arange(len(d)), 8)
    jk = []
    for b in blocks:
        m = np.ones(len(d), bool)
        m[b] = False
        do, dc, _ = stats_for(d[m].reset_index(drop=True), sig[m])
        jk.append(do if kind == "orb" else dc)
    row["K2a_min_over_T"] = float(min(jk) / T)
    row["K2a_pass"] = bool(min(jk) >= 0.5 * T)
    # K3: scan-angle model
    psi = d.theta.values
    A5 = de.design5(d)
    # n = 1 harmonics are identical to the position-offset columns of the 5-parameter model, so n = 2, 3 (amendment 4)
    Asc = np.column_stack([A5, np.cos(2 * psi), np.sin(2 * psi), np.cos(3 * psi), np.sin(3 * psi)])
    c5 = de.wls(A5, d.w.values, sig)[3]
    dsc = c5 - de.wls(Asc, d.w.values, sig)[3]
    cand = D.dorb if kind == "orb" else D.dcurv
    row["K3_scan_frac"] = float(dsc / cand)
    row["K3_pass"] = bool(dsc <= 0.5 * cand)
    # fits
    if kind == "orb":
        P, e, tp = polish(d, sig, D.P_best)
        p = de.wls(de.design_orbit(d, P, e, tp), d.w.values, sig)[0]
        th = np.concatenate([p, [P, e, tp]])
        C = de.full_cov(d, sig, th)
        ef = np.sqrt(np.diag(C))
        a0, inc, Om, w = de.thiele_innes_to_campbell(*p[5:9])
        ea0 = de.campbell_errors(th, C)[0]
        # dark-companion mass from a0: solve a_star = a0/plx AU, a^3 = (m_wd+m) P^2, a_star = a m/(m_wd+m)
        Py = P / 365.25
        f = lambda m: (Py ** 2 * (mwd + m)) ** (1 / 3) * m / (mwd + m) - a0 / S.parallax
        from scipy.optimize import brentq
        try:
            m_c = brentq(f, 1e-6, 10)
            m_hi = brentq(lambda m: (Py ** 2 * (mwd + m)) ** (1 / 3) * m / (mwd + m) - (a0 + ea0) / S.parallax, 1e-6, 10)
        except ValueError:
            m_c = m_hi = np.nan
        row.update(P=P, P_err=ef[9], e=e, e_err=ef[10], a0=a0, a0_err=ea0, inc=inc, m_comp_MJ=m_c * 1047.57,
                   m_comp_hi_MJ=m_hi * 1047.57, a_AU=(Py ** 2 * (mwd + m_c)) ** (1 / 3) if np.isfinite(m_c) else np.nan)
        # K2b split halves (P < 1000 d): Thiele-Innes vectors agree within 3 sigma
        if P < 1000:
            h = len(d) // 2
            parts = []
            for m in (slice(0, h), slice(h, None)):
                dd = d.iloc[m].reset_index(drop=True)
                pp, cc_, _, _ = de.wls(de.design_orbit(dd, P, e, tp), dd.w.values, sig[m])
                parts.append((pp[5:9], cc_[5:9, 5:9]))
            dv = parts[0][0] - parts[1][0]
            chi = float(dv @ np.linalg.solve(parts[0][1] + parts[1][1], dv))
            row["K2b_p"] = float(stats.chi2.sf(chi, 4))
            row["K2b_pass"] = bool(row["K2b_p"] > 0.0027)
    else:
        A = search.design_curv(d)
        p, C, _, _ = de.wls(A, d.w.values, sig)
        acc = np.hypot(p[5], p[6])
        e_acc = np.sqrt(np.diag(C)[5:7]).mean()
        jerk = np.hypot(p[7], p[8])
        row.update(acc_masyr2=acc, acc_err=e_acc, jerk_masyr3=jerk)
        # minimum dark-companion mass at projected separation r (AU): M >= acc * r^2 / G, acc in AU/yr^2
        acc_au = acc / S.parallax
        for r in (3, 10, 30):
            row[f"mmin_MJ_at_{r}AU"] = acc_au * r ** 2 / GAU * 1047.57
    rows.append(row)
    print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in row.items()}, default=str), flush=True)
pd.DataFrame(rows).to_csv(f"out/{tag}_vetting.csv", index=False)
