"""Control for the van Maanen 2 non-reproduction (advisor point 4): the same imposed-model test on other
nss_multiple_orbits OrbitalAlternativeJerk sources. For each: official EPOCH_FLAGS_NSS mask, per-transit binning,
DR4 jitter; chi2 of (a) the free 13-parameter fit at the DR4 P, e, tp; (b) the complete DR4 solution imposed with
only the 5 astrometric parameters refit; (c) DR4 orbit only; (d) DR4 acceleration + jerk only.
Usage: python mo_control.py N   (picks N brightest OrbitalAlternativeJerk sources with G < 15; cached)"""
import os
import sys

import numpy as np
import pandas as pd

import dr4epoch as de
import search
import tap

N = int(sys.argv[1])
os.makedirs("raw/mo", exist_ok=True)
lst = "raw/mo/list.csv"
if not os.path.exists(lst):
    tap.sync(f"SELECT TOP {3 * N} m.*, g.phot_g_mean_mag FROM gaiadr4.nss_multiple_orbits AS m "
             "JOIN gaiadr4.gaia_source AS g ON g.source_id = m.source_id "
             "WHERE m.solution_type = 'OrbitalAlternativeJerk' AND g.phot_g_mean_mag BETWEEN 11 AND 15 "
             "ORDER BY m.significance DESC", lst)
L = pd.read_csv(lst, dtype={"source_id": "int64"})
print(len(L), "OrbitalAlternativeJerk rows listed")
rows = []
for r in L.head(N).itertuples():
    sid = r.source_id
    ep, fl = f"raw/mo/ep_{sid}.csv", f"raw/mo/fl_{sid}.csv"
    if not os.path.exists(ep):
        de.fetch(sid, ep)
    if not os.path.exists(fl):
        de.fetch_nss_flags(sid, fl)
    dc, _ = de.read_ccd(ep, mask=de.nss_mask(fl, "OrbitalAlternativeJerk"), drop_sm=False)
    g = []
    for tid, x in dc.groupby("transit_id"):
        wt = 1 / x.err.values ** 2
        g.append(dict(t_ns=np.sum(wt * x.t_ns) / wt.sum(), theta=np.sum(wt * x.theta) / wt.sum(),
                      w=np.sum(wt * x.w) / wt.sum(), err=1 / np.sqrt(wt.sum()), fw=x.fw.iloc[0]))
    g = pd.DataFrame(g)
    g["dt"] = (g.t_ns - de.T_REF_NS) / de.NS_PER_YR
    sig = np.sqrt(g.err.values ** 2 + (r.astrometric_jitter if np.isfinite(r.astrometric_jitter) else 0) ** 2)
    P, e, tp = r.period, r.eccentricity, r.t_periastron / 365.25
    Ao = de.design_orbit(g, P, e, tp)[:, 5:]
    Ac = search.design_curv(g)[:, 5:]
    A5 = de.design5(g)
    ti = np.array([r.a_thiele_innes, r.b_thiele_innes, r.f_thiele_innes, r.g_thiele_innes])
    acc = np.array([r.acceleration_ra, r.acceleration_dec, r.derivative_acceleration_ra, r.derivative_acceleration_dec])
    chi = lambda imp: de.wls(A5, g.w.values - imp, sig)[3]
    pf, Cf, _, free = de.wls(np.column_stack([A5, Ao, Ac]), g.w.values, sig)
    ef = np.sqrt(np.diag(Cf))
    row = dict(source_id=sid, G=r.phot_g_mean_mag, n=len(g), P=P, a0=r.semi_major_axis,
               acc_dr4=np.hypot(*acc[:2]), free13=free, imposed_full=chi(Ao @ ti + Ac @ acc),
               imposed_orbit_only=chi(Ao @ ti), imposed_acc_only=chi(Ac @ acc), none=chi(0 * g.w.values),
               acc_ra_free=pf[9], acc_ra_dr4=acc[0], acc_dec_free=pf[10], acc_dec_dr4=acc[1],
               acc_err_free=ef[9:11].mean(), B_free=pf[6], B_dr4=ti[1], G_free=pf[8], G_dr4=ti[3])
    rows.append(row)
    print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in row.items()}, flush=True)
pd.DataFrame(rows).to_csv("out/mo_control.csv", index=False)
