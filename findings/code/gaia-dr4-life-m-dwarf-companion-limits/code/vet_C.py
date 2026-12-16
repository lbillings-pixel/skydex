"""Amendment 5 (written before any stage-2 *_b statistic was read): pre-registered vetting of the *_b detections,
adapted from A's vet.py / B's vet_B.py, with C's sigma (late-era R(G)) and C's rescaled statistics.
- kind: 'orb' if S_orb >= T_orb else 'curv' (the triggering statistic; T from out/final_b.json, star's n bin).
- K2a: 8-block jackknife; pass if the smallest jackknife value of the triggering statistic >= 0.5 T.
- K2b: (orbit detections, P < 1000 d) split-half Thiele-Innes agreement; pass if p > 0.0027. Amendment 6 (post hoc,
  the owner's choice): each half's covariance scaled by max(1, chi2_half / (n_half - 9)); the formal-covariance p is kept
  as K2b_p_formal.
- K3: scan-angle harmonics n = 2, 3 added to the 5-parameter model; pass if their chi2 drop <= 0.5 x the candidate's.
- K6: perspective acceleration a_p = -2 mu v_r plx / A (vector along the fitted proper motion; v_r from DR4
  gaia_source; plx as in the search). Remove 0.5 dt^2 (a_p . scan) from the data and recompute; pass if the
  triggering statistic still >= T. No v_r: 'untestable'. Cross-check column: nearest_stars_dynamics persp terms.
- K5: DR4 NSS status (data/nss.csv types and periods); in nearest_stars_dynamics.
- Orbit fit (polished): P, e, a0, companion mass (dark companion, host mass as in the sample); P > 2900 d flagged.
Writes out/vetting_b.csv; raw/vet_rv.csv (DR4 radial velocities, fetched once)."""
import json
import os
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import brentq, minimize

import dr4epoch as de
import search as S
import search_c as SC
from analyse_stage1 import NBINS, nbin

A_KMS = 4.74047


def rs_stats(d, sig, w=None):
    """C's rescaled statistics for one data vector; also raw chi2 drops and best period."""
    y = (d.w.values if w is None else w)[:, None]
    W = 1 / sig ** 2
    n = len(d)
    c5 = S.chi2_many(de.design5(d), y, W)[0]
    cc = S.chi2_many(S.design_curv(d), y, W)[0]
    co, Pb = S.orbit_search(d, y, W)
    co = co[0]
    return dict(S_orb=(c5 - co) / max(co / (n - 12), 1), S_curv=(c5 - cc) / max(cc / (n - 9), 1),
                raw_orb=c5 - co, raw_curv=c5 - cc, P_best=float(Pb[0]))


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


def comp_mass(a0, P, mh, plx):
    Py = P / 365.25
    f = lambda m: (Py ** 2 * (mh + m)) ** (1 / 3) * m / (mh + m) - a0 / plx
    try:
        return brentq(f, 1e-7, 50)
    except ValueError:
        return np.nan


def vet(args):
    D, T, mh, plx, G, rv, nsd_p = args
    sid = int(D["source_id"])
    d, sig, _ = S.prepare(f"data/ep/ep_{sid}.csv", 0.0)
    sig = SC.era_sigma(d, sig, G)
    n = len(d)
    i = nbin(n)
    To, Tc = T[("orb", i)], T[("curv", i)]
    full = rs_stats(d, sig)
    kind = "orb" if full["S_orb"] >= To else "curv"
    key, Tk = ("S_orb", To) if kind == "orb" else ("S_curv", Tc)
    row = dict(source_id=sid, name=D["name"], n=n, kind=kind, S=full[key], T=Tk, S_orb=full["S_orb"], S_curv=full["S_curv"])
    jk = []
    for b in np.array_split(np.arange(n), 8):
        m = np.ones(n, bool)
        m[b] = False
        jk.append(rs_stats(d[m].reset_index(drop=True), sig[m])[key])
    row.update(K2a_min_over_T=float(min(jk) / Tk), K2a_pass=bool(min(jk) >= 0.5 * Tk))
    psi = d.theta.values
    A5 = de.design5(d)
    Asc = np.column_stack([A5, np.cos(2 * psi), np.sin(2 * psi), np.cos(3 * psi), np.sin(3 * psi)])
    dsc = de.wls(A5, d.w.values, sig)[3] - de.wls(Asc, d.w.values, sig)[3]
    cand = full["raw_orb"] if kind == "orb" else full["raw_curv"]
    row.update(K3_scan_frac=float(dsc / cand), K3_pass=bool(dsc <= 0.5 * cand))
    # orbit fit
    P, e, tp = polish(d, sig, full["P_best"])
    p = de.wls(de.design_orbit(d, P, e, tp), d.w.values, sig)[0]
    a0, inc, Om, w = de.thiele_innes_to_campbell(*p[5:9])
    m_c = comp_mass(a0, P, mh, plx)
    row.update(P=P, e=e, a0_mas=a0, inc=inc, m_comp_MJ=m_c * S.MJ_PER_MSUN if m_c == m_c else np.nan,
               P_at_grid_edge=bool(P > 2900))
    if kind == "orb" and P < 1000:
        h = n // 2
        parts = []
        for m in (slice(0, h), slice(h, None)):
            dd = d.iloc[m].reset_index(drop=True)
            pp, cc_, _, c2 = de.wls(de.design_orbit(dd, P, e, tp), dd.w.values, sig[m])
            parts.append((pp[5:9], cc_[5:9, 5:9], max(1.0, c2 / (len(dd) - 9))))
        dv = parts[0][0] - parts[1][0]
        chi_f = float(dv @ np.linalg.solve(parts[0][1] + parts[1][1], dv))
        chi = float(dv @ np.linalg.solve(parts[0][1] * parts[0][2] + parts[1][1] * parts[1][2], dv))
        row.update(K2b_p_formal=float(stats.chi2.sf(chi_f, 4)), K2b_p=float(stats.chi2.sf(chi, 4)),
                   K2b_pass=bool(stats.chi2.sf(chi, 4) > 0.0027))
    # curvature fit and K6
    Ac = S.design_curv(d)
    pc, Cc, _, _ = de.wls(Ac, d.w.values, sig)
    f_c = max(np.sum(((d.w.values - Ac @ pc) / sig) ** 2) / (n - 9), 1.0)
    row.update(acc_ra=pc[5], acc_dec=pc[6], acc_err=float(np.sqrt(np.diag(Cc)[5:7] * f_c).mean()))
    pm = pc[3:5]
    if np.isfinite(rv):
        ap = -2 * pm * (rv / A_KMS) * (plx / 1000 / 206265)
        s_, c_ = np.sin(psi), np.cos(psi)
        wcorr = d.w.values - 0.5 * d.dt.values ** 2 * (ap[0] * s_ + ap[1] * c_)
        after = rs_stats(d, sig, wcorr)
        row.update(rv=rv, persp_ra=ap[0], persp_dec=ap[1], S_after_persp=after[key],
                   K6_pass=bool(after[key] >= Tk), K6="pass" if after[key] >= Tk else "FAIL")
    else:
        row.update(rv=np.nan, K6="untestable")
    if nsd_p is not None:
        row.update(nsd_persp_ra=nsd_p[0], nsd_persp_dec=nsd_p[1])
    return row


if __name__ == "__main__":
    fin = json.load(open("out/final_b.json"))
    T = {}
    for k_, v_ in fin["thresholds"].items():
        key_, rng_ = k_.split("_", 1)
        T[(key_, NBINS.index(tuple(json.loads(rng_.replace("(", "[").replace(")", "]")))))] = v_[0]
    det = pd.read_csv("out/detections_b.csv", dtype={"source_id": "int64"})
    tg = pd.read_csv("data/targets.csv", dtype={"source_id": "int64"}).set_index("source_id")
    if not os.path.exists("raw/vet_rv.csv"):
        from taphelp import q
        rows = []
        ids = list(det.source_id)
        for k in range(0, len(ids), 200):
            rows += q("SELECT source_id, radial_velocity, radial_velocity_error FROM gaiadr4.gaia_source WHERE source_id IN ("
                      + ",".join(str(x) for x in ids[k:k + 200]) + ")")
        pd.DataFrame(rows).to_csv("raw/vet_rv.csv", index=False)
    rvs = pd.read_csv("raw/vet_rv.csv", dtype={"source_id": "int64"}).set_index("source_id").radial_velocity
    nsd = pd.read_csv("data/nsd_all_models.csv", dtype={"source_id": "int64"})
    nsd = nsd[nsd.model_type == "acc"].drop_duplicates("source_id").set_index("source_id")
    jobs = []
    for D in det.to_dict("records"):
        sid = int(D["source_id"])
        r = tg.loc[sid]
        plx = float(r.parallax) if r.parallax == r.parallax else 1000.0 / float(r.dist_st_value)
        nsd_p = (float(nsd.persp_accel_ra[sid]), float(nsd.persp_accel_dec[sid])) if sid in nsd.index else None
        jobs.append((D, T, float(r.m_host), plx, float(r.phot_g_mean_mag), float(rvs.get(sid, np.nan)), nsd_p))
    with Pool(int(os.environ.get("NPROC", "8"))) as pool:
        out = pool.map(vet, jobs, chunksize=1)
    v = pd.DataFrame(out)
    v = v.merge(det[["source_id", "nss_types", "in_nsd", "binary_flag", "blend_flag", "ruwe", "dist_pc", "G"]], on="source_id")
    v.to_csv("out/vetting_b.csv", index=False)
    print(len(v), "vetted; K2a pass", int(v.K2a_pass.sum()), "K3 pass", int(v.K3_pass.sum()), "K6", v.K6.value_counts().to_dict())
