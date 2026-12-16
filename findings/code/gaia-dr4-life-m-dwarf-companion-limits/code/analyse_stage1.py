"""Stage 1 (prereg): thresholds T(n) from pooled Gaussian nulls (controls + stage-1 stars; stage 2 re-pools all),
K0 on controls, PC1 (DR4 NSS orbits recovered), PC2 (accelerations vs nearest_stars_dynamics).
N_searched = targets with >= 20 transits (data/n_transits.csv from count_transits.py; transit counts only).
Writes out/stage1.json, out/stage1_pc1.csv, out/stage1_pc2.csv. Prints nothing about non-PC targets."""
import glob
import json
import os

import numpy as np
import pandas as pd
from scipy import stats

SUF = os.environ.get("SUF", "")  # amendment 3 rerun: SUF=_b (tags and outputs)
NBINS = [(20, 30), (30, 40), (40, 60), (60, 90), (90, 10 ** 6)]


def load(tag):
    out = {}
    for f in glob.glob(f"out/{tag}/*.npz"):
        z = np.load(f)
        out[int(os.path.basename(f)[:-4])] = {k: z[k] for k in z.files}
    return out


def nbin(n):
    return next(i for i, (lo, hi) in enumerate(NBINS) if lo <= n < hi)


def thresholds(stars, alpha):
    T = {}
    for key in ("orb", "curv"):
        for i, _ in enumerate(NBINS):
            x = np.concatenate([r[f"null_{key}"] for r in stars if nbin(int(r["n_transit"])) == i] or [np.array([])])
            if len(x) < 500:
                T[(key, i)] = (np.nan, len(x))
                continue
            x99 = np.percentile(x, 99)
            scale = np.mean(x[x > x99] - x99)
            T[(key, i)] = (float(x99 + scale * np.log(0.01 / alpha)), len(x))
    return T


def detect(r, T):
    i = nbin(int(r["n_transit"]))
    return bool(r["S_orb"] >= T[("orb", i)][0] or r["S_curv"] >= T[("curv", i)][0])


if __name__ == "__main__":
    C, S1 = load("controls" + SUF), load("stage1" + SUF)
    nt = pd.read_csv("data/n_transits.csv")
    N = int((nt.n_transit >= 20).sum())
    alpha = 0.025 / N
    T = thresholds(list(C.values()) + list(S1.values()), alpha)
    # K0
    exceed = sum(detect(r, T) for r in C.values())
    mu = len(C) * 2 * alpha
    k0_max = int(stats.poisson.ppf(0.999, mu))
    k0 = dict(n_controls=len(C), exceed=int(exceed), expected=mu, max_allowed=k0_max, passed=bool(exceed <= k0_max),
              exceed_orb=int(sum(r["S_orb"] >= T[("orb", nbin(int(r["n_transit"])))][0] for r in C.values())),
              exceed_curv=int(sum(r["S_curv"] >= T[("curv", nbin(int(r["n_transit"])))][0] for r in C.values())))
    # PC1
    tg = pd.read_csv("data/targets.csv", dtype={"source_id": "int64"})
    nss = pd.read_csv("data/nss.csv", dtype={"source_id": "int64"})
    nss = nss[nss.solution_type.isin(["Orbital", "OrbitalAlternative", "AstroSpectroSB1"]) & nss.period.between(30, 3000)
              & (nss.significance > 20)].sort_values("significance", ascending=False).drop_duplicates("source_id")
    rows = []
    for r in nss.itertuples():
        z = S1.get(r.source_id)
        name = tg.set_index("source_id").main_id.get(r.source_id)
        if z is None:
            rows.append(dict(source_id=r.source_id, name=name, nss_P=r.period, status="no result"))
            continue
        ratio = float(z["P_best"]) / r.period
        rows.append(dict(source_id=r.source_id, name=name, nss_type=r.solution_type, nss_P=r.period, nss_sig=r.significance,
                         n=int(z["n_transit"]), S_orb=float(z["S_orb"]), S_curv=float(z["S_curv"]), P_best=float(z["P_best"]),
                         detected=detect(z, T), P_within10=bool(abs(ratio - 1) <= 0.1),
                         alias=bool(abs(ratio - 2) <= 0.2 or abs(ratio - 0.5) <= 0.05)))
    p1 = pd.DataFrame(rows)
    p1.to_csv(f"out/stage1_pc1{SUF}.csv", index=False)
    res = p1[p1.status.ne("no result")] if "status" in p1 else p1
    det = res[res.detected]
    pc1 = dict(n=len(res), detected=int(len(det)), frac_detected=float(len(det) / max(len(res), 1)),
               P_within10=int(det.P_within10.sum()), frac_P=float(det.P_within10.sum() / max(len(det), 1)),
               alias=int(det.alias.sum()))
    pc1["passed"] = bool(pc1["frac_detected"] >= 0.8 and pc1["frac_P"] >= 0.8)
    # PC2
    A = pd.read_csv("data/nsd_acc.csv", dtype={"source_id": "int64"})
    PC2_REF = os.environ.get("PC2_REF", "acc")  # amendment 4: 'jrk' (reference row of the same model as our fit)
    if PC2_REF != "acc":
        allm = pd.read_csv("data/nsd_all_models.csv", dtype={"source_id": "int64"})
        ref = allm[allm.model_type == PC2_REF].drop_duplicates("source_id")
        A = A[["source_id"]].merge(ref, on="source_id", how="inner")
    rows = []
    for r in A.itertuples():
        z = S1.get(r.source_id)
        if z is None:
            rows.append(dict(source_id=r.source_id, status="no result"))
            continue
        a, e = z["acc"], z["acc_err"]
        dra = (a[0] - r.accel_ra) / np.hypot(e[0], r.accel_ra_error)
        ddec = (a[1] - r.accel_dec) / np.hypot(e[1], r.accel_dec_error)
        dra_p = (a[0] - r.accel_ra - r.persp_accel_ra) / np.hypot(e[0], r.accel_ra_error)
        ddec_p = (a[1] - r.accel_dec - r.persp_accel_dec) / np.hypot(e[1], r.accel_dec_error)
        rows.append(dict(source_id=r.source_id, name=tg.set_index("source_id").main_id.get(r.source_id),
                         ours_ra=a[0], ours_dec=a[1], ours_err=float(np.mean(e)), nsd_ra=r.accel_ra, nsd_dec=r.accel_dec,
                         nsd_err=float(np.mean([r.accel_ra_error, r.accel_dec_error])), z_ra=dra, z_dec=ddec,
                         agree=bool(max(abs(dra), abs(ddec)) <= 3), agree_with_persp=bool(max(abs(dra_p), abs(ddec_p)) <= 3)))
    p2 = pd.DataFrame(rows)
    p2.to_csv(f"out/stage1_pc2{SUF}.csv", index=False)
    r2 = p2[p2.get("status", pd.Series(index=p2.index, dtype=object)).ne("no result")]
    pc2 = dict(n=len(r2), agree=int(r2.agree.sum()), frac=float(r2.agree.mean()) if len(r2) else np.nan,
               agree_with_persp=int(r2.agree_with_persp.sum()))
    pc2["passed"] = bool(len(r2) and pc2["frac"] >= 0.8)
    pc2["reference_model"] = PC2_REF
    out = dict(N_searched=N, alpha=alpha, thresholds={f"{k}_{NBINS[i]}": v for (k, i), v in T.items()}, K0=k0, PC1=pc1, PC2=pc2)
    json.dump(out, open(f"out/stage1{SUF}.json", "w"), indent=1, default=str)
    print(json.dumps(out, indent=1, default=str))
