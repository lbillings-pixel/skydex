"""Amendment 3: apply the pre-registered rules to out/<tag>/*.npz. Order: K0 calibration -> thresholds ->
detections -> completeness exposures per cell and group. Writes out/<tag>_results.json, _stars.csv,
_detections.csv, _exposure.csv. Usage: python analyse_results.py s40"""
import glob
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

tag = sys.argv[1]
s = pd.read_csv(f"data/{tag}.csv", dtype={"source_id": "int64"})
rows, nulls_orb, inj = [], [], []
for f in sorted(glob.glob(f"out/{tag}/*.npz")):
    z = np.load(f)
    sid = int(os.path.basename(f)[:-4])
    if not bool(z["ok"]) if z["ok"].shape == () else False:
        rows.append(dict(source_id=sid, ok=False, n_transit=int(z["n_transit"])))
        continue
    do, dc = z["dchi2_orb"], z["dchi2_curv"]
    do_rs, dc_rs = z["dchi2_orb_rs"], z["dchi2_curv_rs"]
    nsim = 200
    rows.append(dict(source_id=sid, ok=True, n_transit=int(z["n_transit"]), n_dropped=int(z["n_dropped"]),
                     sig_med=float(z["sig_med"]), chi2_5=float(z["chi2_5"][0]),
                     dorb=float(do[0]), dorb_rs=float(do_rs[0]), dcurv=float(dc[0]), dcurv_rs=float(dc_rs[0]),
                     P_best=float(z["P_best"][0]),
                     p_orb=float((np.sum(do[1:nsim + 1] >= do[0]) + 1) / (nsim + 1)),
                     p_curv=float(stats.chi2.sf(dc[0], 4))))
    nulls_orb.append(do[1:nsim + 1])
    k = slice(nsim + 1, None)
    inj.append(pd.DataFrame(dict(source_id=sid, mp=z["inj_mp"], a=z["inj_a"], P_d=z["inj_P_d"], a0=z["inj_a0"],
                                 dorb=do[k], dorb_rs=do_rs[k], dcurv=dc[k], dcurv_rs=dc_rs[k])))
st = pd.DataFrame(rows).merge(s[["source_id", "WDJ_Name", "SpT", "polluted", "phot_g_mean_mag", "parallax",
                                 "corrected_mass", "gaia_mass", "nss_types", "exo_cand", "comment", "ruwe"]],
                              on="source_id", how="left")
ok = st[st.ok == True].copy()  # noqa: E712
N = len(ok)
alpha = 0.025 / N
res = dict(n_sample=len(s), n_with_output=len(st), n_searched=N, alpha=alpha,
           n_P=int(ok.polluted.sum()), n_N=int((~ok.polluted.astype(bool)).sum()))

# ---- K0 calibration (N group) ----
Ng = ok[~ok.polluted.astype(bool)]
pool = np.concatenate(nulls_orb)
x99 = float(np.percentile(pool, 99))
ks_orb = stats.kstest(Ng.p_orb, "uniform") if len(Ng) else stats.kstest(ok.p_orb, "uniform")
ks_curv = stats.kstest(Ng.p_curv, "uniform") if len(Ng) else stats.kstest(ok.p_curv, "uniform")
exc = int((Ng.dorb > x99).sum())
lam = 0.01 * len(Ng)
lo, hi = stats.poisson.ppf(0.0005, lam), stats.poisson.ppf(0.9995, lam)
k0_pass = (ks_orb.pvalue > 0.01) and (ks_curv.pvalue > 0.01) and (lo <= exc <= hi)
if len(Ng) == 0:  # amendment 10: no N group (S100P); carry over the S40 outcome (K0 failed)
    k0_pass = False
res["K0"] = dict(ks_orb_p=ks_orb.pvalue, ks_curv_p=ks_curv.pvalue, exceed_p99=exc, expected=lam,
                 poisson_999_range=[lo, hi], passed=bool(k0_pass))
print("K0:", json.dumps(res["K0"]))

# ---- thresholds ----
T_curv = float(stats.chi2.isf(alpha, 4))
tail = pool[pool > x99] - x99
lam_t = float(tail.mean())
T_orb = x99 + lam_t * np.log(0.01 / alpha)
res.update(T_curv=T_curv, T_orb=float(T_orb), x99=x99, tail_scale=lam_t, n_null_pool=int(len(pool)),
           null_max=float(pool.max()), null_exceed_T_orb=int((pool > T_orb).sum()))
print(f"N={N} alpha={alpha:.2e} T_curv={T_curv:.1f} T_orb={T_orb:.1f} (x99={x99:.1f}, scale={lam_t:.2f}); "
      f"pooled nulls above T_orb: {res['null_exceed_T_orb']} of {len(pool)}")


def detect(do, do_rs, dc, dc_rs, use_rs_only):
    if use_rs_only:
        return (do_rs > T_orb) | (dc_rs > T_curv)
    return ((do > T_orb) & (do_rs > T_orb)) | ((dc > T_curv) & (dc_rs > T_curv))


rs_only = not k0_pass
res["rule"] = "rs-only (K0 failed)" if rs_only else "raw AND rs"
ok["det"] = detect(ok.dorb, ok.dorb_rs, ok.dcurv, ok.dcurv_rs, rs_only)
ok["det_orb"] = (ok.dorb_rs > T_orb) & ((ok.dorb > T_orb) | rs_only)
ok["det_curv"] = (ok.dcurv_rs > T_curv) & ((ok.dcurv > T_curv) | rs_only)
det = ok[ok.det].sort_values("dorb", ascending=False)
det.to_csv(f"out/{tag}_detections.csv", index=False)
res["n_det"] = int(len(det))
res["n_det_P"] = int(det.polluted.astype(bool).sum())
res["n_det_N"] = int((~det.polluted.astype(bool)).sum())
print(f"detections: {len(det)} (P {res['n_det_P']}, N {res['n_det_N']})")

# ---- completeness per cell ----
inj = pd.concat(inj, ignore_index=True).merge(ok[["source_id", "polluted", "SpT"]], on="source_id")
inj["det"] = detect(inj.dorb, inj.dorb_rs, inj.dcurv, inj.dcurv_rs, rs_only)
abins, mbins = [0.3, 1, 3, 10], [1, 4, 13, 80]
inj["a_bin"] = pd.cut(inj.a, abins, right=False)
inj["m_bin"] = pd.cut(inj.mp, mbins, right=False)
per = inj.dropna(subset=["a_bin", "m_bin"]).groupby(["source_id", "a_bin", "m_bin"], observed=True).det.mean()
per = per.reset_index().merge(ok[["source_id", "polluted", "SpT"]], on="source_id")
per["grp"] = np.where(per.polluted.astype(bool), "P", "N")
expo = per.groupby(["grp", "a_bin", "m_bin"], observed=True).det.sum().unstack("grp")
expo.columns = [f"sum_c_{c}" for c in expo.columns]
per["hgrp"] = np.where(per.SpT.astype(str).str.startswith("DA"),
                       np.where(per.polluted.astype(bool), "DAZ", "DA"), "other")
expo2 = per[per.hgrp != "other"].groupby(["hgrp", "a_bin", "m_bin"], observed=True).det.sum().unstack("hgrp")
expo2.columns = [f"sum_c_{c}" for c in expo2.columns]
expo = expo.join(expo2)
expo.to_csv(f"out/{tag}_exposure.csv")
print(expo.round(1).to_string())
# injection-level summary (for INJECTION-style table)
inj["snr"] = np.nan
res["inj_n"] = int(len(inj))
res["inj_det_frac"] = float(inj.det.mean())
st.merge(ok[["source_id", "det", "det_orb", "det_curv"]], on="source_id", how="left").to_csv(f"out/{tag}_stars.csv",
                                                                                            index=False)
json.dump(res, open(f"out/{tag}_results.json", "w"), indent=1, default=float)
