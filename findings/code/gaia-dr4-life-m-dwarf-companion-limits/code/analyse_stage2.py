"""Stage 2 (prereg + amendment 2): final thresholds from the pooled nulls of controls and all targets; K0, PC1, PC2
re-evaluated at them; detections; per-star limits M90(P), M50(P). Stars in an n bin without a threshold, or with
< 20 transits, are "not searched".
Writes out/final.json, out/final_pc1.csv, out/final_pc2.csv, out/detections.csv, out/limits.csv (long: star x P),
out/limits_summary.csv (one row per searched target; no limits for detections), out/not_searched.csv."""
import json
import os

import numpy as np
import pandas as pd
from scipy import stats

from analyse_stage1 import NBINS, detect, load, nbin, thresholds

SUF = os.environ.get("SUF", "")  # amendment 3 rerun: SUF=_b
LEVELS = (0.9, 0.5)


def mlim(M, c, level):
    """Lowest mass with completeness >= level, interpolated in log mass; inf if not reached."""
    ok = np.nonzero(c >= level)[0]
    if not len(ok):
        return np.inf
    i = ok[0]
    if i == 0:
        return float(M[0])
    f = (level - c[i - 1]) / (c[i] - c[i - 1])
    return float(np.exp(np.log(M[i - 1]) + f * (np.log(M[i]) - np.log(M[i - 1]))))


def limits(z, T, m_host):
    i = nbin(int(z["n_transit"]))
    hit = (z["inj_orb"] >= T[("orb", i)][0]) | (z["inj_curv"] >= T[("curv", i)][0])
    P, M = z["inj_P"], z["inj_M"]
    rows = []
    for p in np.unique(P):
        mg = np.unique(M[P == p])
        c = np.array([hit[(P == p) & (M == m)].mean() for m in mg])
        rows.append(dict(P_d=float(p), a_au=float((m_host * (p / 365.25) ** 2) ** (1 / 3)),
                         M90_MJ=mlim(mg, c, 0.9), M50_MJ=mlim(mg, c, 0.5)))
    return rows


if __name__ == "__main__":
    C, S1, S2 = load("controls" + SUF), load("stage1" + SUF), load("stage2" + SUF)
    TG = {**S1, **S2}
    # a star whose transit count fell below 20 after the frozen one-outlier rejection is outside every n bin
    below20 = {k for k, v in TG.items() if int(v["n_transit"]) < 20}
    TG = {k: v for k, v in TG.items() if k not in below20}
    nt = pd.read_csv("data/n_transits.csv")
    N = int((nt.n_transit >= 20).sum())
    alpha = 0.025 / N
    T = thresholds(list(C.values()) + list(TG.values()), alpha)
    has_T = {i: bool(np.isfinite(T[("orb", i)][0]) and np.isfinite(T[("curv", i)][0])) for i in range(len(NBINS))}
    era = {bool(z["era_applied"]) for z in list(C.values()) + list(TG.values())}

    # K0
    Cs = [r for r in C.values() if has_T[nbin(int(r["n_transit"]))]]
    exceed = sum(detect(r, T) for r in Cs)
    mu = len(Cs) * 2 * alpha
    k0 = dict(n_controls=len(Cs), exceed=int(exceed), expected=mu, max_allowed=int(stats.poisson.ppf(0.999, mu)))
    k0["passed"] = bool(exceed <= k0["max_allowed"])

    tg = pd.read_csv("data/targets.csv", dtype={"source_id": "int64"}).set_index("source_id")

    # PC1 at final thresholds (same rule as stage 1)
    nss = pd.read_csv("data/nss.csv", dtype={"source_id": "int64"})
    nss = nss[nss.solution_type.isin(["Orbital", "OrbitalAlternative", "AstroSpectroSB1"]) & nss.period.between(30, 3000)
              & (nss.significance > 20)].sort_values("significance", ascending=False).drop_duplicates("source_id")
    rows = []
    for r in nss.itertuples():
        z = TG.get(r.source_id)
        if z is None or not has_T[nbin(int(z["n_transit"]))]:
            continue
        ratio = float(z["P_best"]) / r.period
        rows.append(dict(source_id=r.source_id, name=tg.main_id.get(r.source_id), nss_type=r.solution_type, nss_P=r.period,
                         n=int(z["n_transit"]), S_orb=float(z["S_orb"]), S_curv=float(z["S_curv"]),
                         P_best=float(z["P_best"]), detected=detect(z, T), P_within10=bool(abs(ratio - 1) <= 0.1),
                         alias=bool(abs(ratio - 2) <= 0.2 or abs(ratio - 0.5) <= 0.05)))
    p1 = pd.DataFrame(rows)
    p1.to_csv(f"out/final_pc1{SUF}.csv", index=False)
    det1 = p1[p1.detected]
    pc1 = dict(n=len(p1), detected=int(len(det1)), frac_detected=len(det1) / max(len(p1), 1),
               P_within10=int(det1.P_within10.sum()), frac_P=float(det1.P_within10.sum() / max(len(det1), 1)),
               alias=int(det1.alias.sum()))
    pc1["passed"] = bool(pc1["frac_detected"] >= 0.8 and pc1["frac_P"] >= 0.8)

    # PC2 does not depend on thresholds: carried from stage 1 (copied for completeness)
    pc2 = json.load(open(f"out/stage1{SUF}.json"))["PC2"]

    # detections, limits, not searched
    det, lim, summ, notsearched = [], [], [], []
    for sid, row in tg.iterrows():
        z = TG.get(sid)
        if sid in below20:
            notsearched.append(dict(source_id=sid, name=row.main_id, reason="19 transits after one-outlier rejection"))
            continue
        if z is None:
            notsearched.append(dict(source_id=sid, name=row.main_id, reason="< 20 transits or no epochs"))
            continue
        i = nbin(int(z["n_transit"]))
        if not has_T[i]:
            notsearched.append(dict(source_id=sid, name=row.main_id, reason=f"n bin {NBINS[i]} has no threshold"))
            continue
        if detect(z, T):  # limits are not computed for detections (see below)
            det.append(dict(source_id=sid, name=row.main_id, dist_pc=row.dist_pc_dr4, G=row.phot_g_mean_mag,
                            n=int(z["n_transit"]), S_orb=float(z["S_orb"]), T_orb=T[("orb", i)][0],
                            S_curv=float(z["S_curv"]), T_curv=T[("curv", i)][0], P_best=float(z["P_best"]),
                            chi2nu_5=float(z["chi2nu_5"]), nss_types=row.nss_types, in_nsd=row.in_nsd, pc1=row.pc1,
                            pc2=row.pc2, binary_flag=row.binary_flag, blend_flag=row.blend_flag, ruwe=row.ruwe))
        isdet = detect(z, T)
        if isdet:  # injections ride on the real data: a detected signal makes every injection "detected"
            summ.append(dict(source_id=sid, name=row.main_id, dist_pc=row.dist_pc_dr4, G=row.phot_g_mean_mag,
                             m_host=row.m_host, mass_default=row.mass_default, n=int(z["n_transit"]),
                             M90_min_MJ=np.nan, P_at_min_d=np.nan, M90_P300_MJ=np.nan, M90_P1000_MJ=np.nan,
                             detected=True))
            continue
        L = limits(z, T, float(row.m_host))
        for l_ in L:
            lim.append(dict(source_id=sid, name=row.main_id, **l_))
        m90 = np.array([l_["M90_MJ"] for l_ in L])
        Ps = np.array([l_["P_d"] for l_ in L])
        summ.append(dict(source_id=sid, name=row.main_id, dist_pc=row.dist_pc_dr4, G=row.phot_g_mean_mag,
                         m_host=row.m_host, mass_default=row.mass_default, n=int(z["n_transit"]),
                         M90_min_MJ=float(m90.min()), P_at_min_d=float(Ps[m90.argmin()]),
                         M90_P300_MJ=float(m90[np.argmin(abs(Ps - 300))]), M90_P1000_MJ=float(m90[np.argmin(abs(Ps - 1000))]),
                         detected=False))
    pd.DataFrame(det).to_csv(f"out/detections{SUF}.csv", index=False)
    pd.DataFrame(lim).to_csv(f"out/limits{SUF}.csv", index=False)
    S = pd.DataFrame(summ)
    S.to_csv(f"out/limits_summary{SUF}.csv", index=False)
    pd.DataFrame(notsearched).to_csv(f"out/not_searched{SUF}.csv", index=False)

    out = dict(N_searched=N, alpha=alpha, era_applied=sorted(era), n_targets_with_result=len(TG),
               thresholds={f"{k}_{NBINS[i]}": v for (k, i), v in T.items()}, K0=k0, PC1=pc1, PC2_stage1=pc2,
               n_searched_with_threshold=len(S), n_not_searched=len(notsearched), n_detections=len(det),
               n_detections_with_nss=int(sum(1 for d in det if isinstance(d["nss_types"], str))),
               M90_min_median_MJ=float(np.median(S[~S.detected].M90_min_MJ)) if len(S) else None,
               M90_P300_median_MJ=float(np.median(S[~S.detected].M90_P300_MJ)) if len(S) else None,
               M90_P1000_median_MJ=float(np.median(S[~S.detected].M90_P1000_MJ)) if len(S) else None)
    json.dump(out, open(f"out/final{SUF}.json", "w"), indent=1, default=str)
    print(json.dumps(out, indent=1, default=str))
