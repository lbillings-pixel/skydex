"""van Maanen 2: once the perspective term for the DR4 RVS velocity is in the model (as DR4 applied it), does the epoch
data need DR4's 6.24 d orbit? Official NSS mask, per-transit binning, DR4 jitter (as persp_test.py).
Models (5 astrometric parameters always refit):
  M1  persp(RVS) + DR4 acc/jerk + DR4 orbit       (the published solution as DR4 would evaluate it)
  M2  persp(RVS) + DR4 acc/jerk, no orbit
  M3  persp(RVS) + DR4 acc/jerk + orbit free at DR4 P, e, tp
  M4  persp(RVS) + free acc/jerk + DR4 orbit
  M5  persp(RVS) + free acc/jerk, no orbit
  M6  persp(RVS) + free acc/jerk + orbit free at DR4 P, e, tp
  M7  no perspective, no acc/jerk, no orbit (plain 5-parameter)
  M8  no perspective, free acc/jerk, no orbit
"""
import json

import numpy as np
import pandas as pd

import dr4epoch as de
import search

SID = 2552928187080872832
r = pd.read_csv("raw/vm2_multi.csv").iloc[0]
rv = pd.read_csv("raw/all_source_rvs.csv", dtype={"source_id": "int64"}).set_index("source_id").loc[SID]
vr = float(rv.radial_velocity_single)

dc, _ = de.read_ccd(f"data/ep/ep_{SID}.csv", mask=de.nss_mask(f"raw/flnss_{SID}.csv", "OrbitalAlternativeJerk"),
                    drop_sm=False)
g = []
for t, x in dc.groupby("transit_id"):
    wt = 1 / x.err.values ** 2
    g.append(dict(t_ns=np.sum(wt * x.t_ns) / wt.sum(), theta=np.sum(wt * x.theta) / wt.sum(),
                  w=np.sum(wt * x.w) / wt.sum(), err=1 / np.sqrt(wt.sum()), fw=x.fw.iloc[0]))
g = pd.DataFrame(g)
g["dt"] = (g.t_ns - de.T_REF_NS) / de.NS_PER_YR
sig = np.sqrt(g.err.values ** 2 + r.astrometric_jitter ** 2)
A5 = de.design5(g)
Ao = de.design_orbit(g, r.period, r.eccentricity, r.t_periastron / 365.25)[:, 5:]
Ac = search.design_curv(g)[:, 5:]
s, c = np.sin(g.theta.values), np.cos(g.theta.values)
k = (r.parallax / 1000 / 206265) / 4.74047
persp = vr * (-(g.dt.values ** 2) * (s * r.pmra + c * r.pmdec) * k - g.dt.values * g.fw.values * r.parallax * k)
ti_dr4 = np.array([r.a_thiele_innes, r.b_thiele_innes, r.f_thiele_innes, r.g_thiele_innes])
acc_dr4 = np.array([r.acceleration_ra, r.acceleration_dec, r.derivative_acceleration_ra, r.derivative_acceleration_dec])
w = g.w.values


def fit(extra_cols, fixed):
    A = np.column_stack([A5] + extra_cols)
    p, C, _, chi2 = de.wls(A, w - fixed, sig)
    return p, C, chi2


out = {"n": len(g), "vr_rvs": vr}
out["M1"] = fit([], persp + Ac @ acc_dr4 + Ao @ ti_dr4)[2]
out["M2"] = fit([], persp + Ac @ acc_dr4)[2]
p, C, out["M3"] = fit([Ao], persp + Ac @ acc_dr4)
out["M3_TI"], out["M3_TI_err"] = p[5:9].tolist(), np.sqrt(np.diag(C)[5:9]).tolist()
out["M3_a0"] = de.thiele_innes_to_campbell(*p[5:9])[0]
out["M4"] = fit([Ac], persp + Ao @ ti_dr4)[2]
out["M5"] = fit([Ac], persp)[2]
p, C, out["M6"] = fit([Ac, Ao], persp)
out["M6_TI"], out["M6_TI_err"] = p[9:13].tolist(), np.sqrt(np.diag(C)[9:13]).tolist()
out["M6_a0"] = de.thiele_innes_to_campbell(*p[9:13])[0]
out["M7"] = fit([], 0)[2]
out["M8"] = fit([Ac], 0)[2]
# which part of the perspective term does the orbit absorb? (position part is a pure dt^2 along the PM, which free
# acc/jerk absorbs; the parallax-rate part dt*f_w is not representable by the 5 parameters or acc/jerk)
px_only = vr * (-g.dt.values * g.fw.values * r.parallax * k)
out["M9_plxrate_only_freeacc_noorbit"] = fit([Ac], px_only)[2]
p, C, out["M10_plxrate_only_freeacc_freeorbit"] = fit([Ac, Ao], px_only)
out["M10_a0"] = de.thiele_innes_to_campbell(*p[9:13])[0]
# red team (vM2 round 1): like-for-like no-correction orbit, with acc/jerk free (same model as M6 minus the correction)
p, C, out["M11_nocorr_freeacc_freeorbit"] = fit([Ac, Ao], 0)
ti, Cti = p[9:13], C[9:13, 9:13]
out["M11_TI"], out["M11_TI_err"] = ti.tolist(), np.sqrt(np.diag(Cti)).tolist()
out["M11_a0"] = de.thiele_innes_to_campbell(*ti)[0]
rng = np.random.default_rng(1)
draws = [de.thiele_innes_to_campbell(*x)[0] for x in rng.multivariate_normal(ti, Cti, 4000)]
out["M11_a0_err"] = float(np.std(draws))
# noise-only distribution of the fitted a0 for this design (95th percentile)
null = [de.thiele_innes_to_campbell(*x)[0] for x in rng.multivariate_normal(np.zeros(4), Cti, 4000)]
out["M11_a0_null_p95"] = float(np.percentile(null, 95))
# velocity preferred by the parallax-change term alone (acc/jerk free, no orbit)
Axr = -g.dt.values * g.fw.values * r.parallax * k
p, C, _ = fit([Ac, Axr], 0)
out["M12_vr_from_plx_term_noorbit"], out["M12_vr_err"] = p[9], np.sqrt(C[9, 9])

# period scan (1.05-400 d, log grid), e in {0, 0.35, 0.68, 0.85} x 8 periastron phases, acc/jerk free,
# with and without the correction; best chi2 per period
P_grid = np.exp(np.arange(np.log(1.05), np.log(400), 0.0004))  # red team round 2: peaks ~0.003 wide in ln P
scan = {"with": [], "without": []}
for P in P_grid:
    best = {"with": np.inf, "without": np.inf}
    for e in (0.0, 0.35, 0.68, 0.85):
        for ph in range(8 if e > 0 else 1):
            Aoo = de.design_orbit(g, P, e, ph / 8 * P / 365.25)[:, 5:]
            for key, fixed in (("with", persp), ("without", 0)):
                best[key] = min(best[key], fit([Ac, Aoo], fixed)[2])
    for key in scan:
        scan[key].append(best[key])
for key in scan:
    a = np.array(scan[key])
    i = int(np.argmin(a))
    j = int(np.argmin(np.abs(P_grid - r.period)))
    near = (np.abs(P_grid - r.period) / r.period) < 0.01
    out[f"scan_{key}_best_P"], out[f"scan_{key}_best_chi2"] = P_grid[i], a[i]
    out[f"scan_{key}_median_chi2"] = float(np.median(a))
    loc = np.where((a[1:-1] < a[:-2]) & (a[1:-1] < a[2:]))[0] + 1  # local minima (peaks in the periodogram)
    out[f"scan_{key}_n_peaks"] = int(len(loc))
    out[f"scan_{key}_rank_near_DR4P"] = int((a[loc] < a[near].min()).sum()) + 1  # rank among peaks
    out[f"scan_{key}_chi2_near_DR4P"] = float(a[near].min())
    srt = loc[np.argsort(a[loc])][:3]
    out[f"scan_{key}_top3_P"] = [float(P_grid[x]) for x in srt]
    out[f"scan_{key}_top3_chi2"] = [float(a[x]) for x in srt]
pd.DataFrame({"P_d": P_grid, "chi2_with_correction": scan["with"], "chi2_without": scan["without"]}).to_csv(
    "out/vm2_period_scan.csv", index=False)
out["DR4_TI"], out["DR4_a0"] = ti_dr4.tolist(), float(r.semi_major_axis)
out = {kk: (round(float(v), 4) if np.isscalar(v) else [round(float(x), 4) for x in v]) for kk, v in out.items()}
print(json.dumps(out, indent=1))
json.dump(out, open("out/vm2_orbit_test.json", "w"), indent=1)
