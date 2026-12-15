"""van Maanen 2 (DR4 2552928187080872832): our acceleration/jerk fit vs the DR4 nss_multiple_orbits
OrbitalAlternativeJerk solution. Three data selections: (1) our pipeline (search.prepare with the noise model),
(2) per-transit binning with the official EPOCH_FLAGS_NSS mask for that solution type, err (+) DR4 jitter,
(3) as (2) but fitting the full DR4 model shape (orbit + acceleration + jerk) with the DR4 values fixed vs free."""
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

import dr4epoch as de
import search

SID = 2552928187080872832
ep = f"data/ep/ep_{SID}.csv"
fl = f"raw/flnss_{SID}.csv"
if not os.path.exists(fl):
    de.fetch_nss_flags(SID, fl)
dr4 = pd.read_csv("raw/vm2_multi.csv").iloc[0]
nm = pd.read_csv("data/noise_model.csv")
print("NSS flag solution types:", pd.read_csv(fl).solution_type.value_counts().to_dict())


def fit_curv(d, sig, label):
    A = search.design_curv(d)
    p, C, r, chi2 = de.wls(A, d.w.values, sig)
    e = np.sqrt(np.diag(C))
    c5 = de.wls(de.design5(d), d.w.values, sig)[3]
    print(f"[{label}] n={len(d)} chi2_5={c5:.1f} chi2_curv={chi2:.1f} dchi2={c5 - chi2:.1f} (p={stats.chi2.sf(c5 - chi2, 4):.3g})")
    print(f"   acc_ra* {p[5]:+.4f} +- {e[5]:.4f}  acc_dec {p[6]:+.4f} +- {e[6]:.4f} mas/yr^2 | "
          f"jerk_ra* {p[7]:+.4f} +- {e[7]:.4f}  jerk_dec {p[8]:+.4f} +- {e[8]:.4f} mas/yr^3")
    print(f"   DR4: acc_ra {dr4.acceleration_ra:+.4f} +- {dr4.acceleration_ra_error:.4f}  acc_dec {dr4.acceleration_dec:+.4f} "
          f"+- {dr4.acceleration_dec_error:.4f} | jerk_ra {dr4.derivative_acceleration_ra:+.4f}  jerk_dec "
          f"{dr4.derivative_acceleration_dec:+.4f}")
    # chi2 with DR4 acceleration+jerk imposed (5 linear params refit)
    for conv, fac in (("a*dt^2/2", 1.0), ("a*dt^2", 2.0)):
        imposed = (fac * (A[:, 5] * dr4.acceleration_ra + A[:, 6] * dr4.acceleration_dec)
                   + A[:, 7] * dr4.derivative_acceleration_ra + A[:, 8] * dr4.derivative_acceleration_dec)
        c_imp = de.wls(de.design5(d), d.w.values - imposed, sig)[3]
        print(f"   chi2 with DR4 acc/jerk imposed ({conv}): {c_imp:.1f}  (vs free {chi2:.1f}; 5-par {c5:.1f})")
    return p, e


# (1) our pipeline
s_G = float(nm.s_G.values[0])
d, sig, nd = search.prepare(ep, s_G)
fit_curv(d, sig, f"pipeline, s_G={s_G:.3f}")
# (2) official NSS mask, binned, DR4 jitter
for stype in pd.read_csv(fl).solution_type.unique():
    mask = de.nss_mask(fl, stype)
    dc, _ = de.read_ccd(ep, mask=mask, drop_sm=False)
    g = []
    for tid, x in dc.groupby("transit_id"):
        wt = 1 / x.err.values ** 2
        g.append(dict(t_ns=np.sum(wt * x.t_ns) / wt.sum(), theta=np.sum(wt * x.theta) / wt.sum(),
                      w=np.sum(wt * x.w) / wt.sum(), err=1 / np.sqrt(wt.sum()), fw=x.fw.iloc[0]))
    g = pd.DataFrame(g)
    g["dt"] = (g.t_ns - de.T_REF_NS) / de.NS_PER_YR
    sig2 = np.sqrt(g.err.values ** 2 + dr4.astrometric_jitter ** 2)
    fit_curv(g, sig2, f"NSS mask '{stype}', DR4 jitter {dr4.astrometric_jitter:.4f}")


# (4) the DR4 OrbitalAlternativeJerk orbit itself: P, e, t_periastron fixed at the DR4 values, Thiele-Innes refit
#     (linear), with and without acceleration+jerk terms; no look-elsewhere penalty (period given)
print("\nDR4 orbit test (P, e, tp fixed):")
P, e, tp = dr4.period, dr4.eccentricity, dr4.t_periastron / 365.25
for label, dd, ss in (("pipeline", d, sig), ("NSS mask + DR4 jitter", g, sig2)):
    A5 = de.design5(dd)
    Ao = de.design_orbit(dd, P, e, tp)
    Aoc = np.column_stack([Ao, search.design_curv(dd)[:, 5:]])
    c5 = de.wls(A5, dd.w.values, ss)[3]
    po, Co, _, co = de.wls(Ao, dd.w.values, ss)
    coc = de.wls(Aoc, dd.w.values, ss)[3]
    ccv = de.wls(search.design_curv(dd), dd.w.values, ss)[3]
    a0, inc, Om, w = de.thiele_innes_to_campbell(*po[5:9])
    print(f"  [{label}] dchi2 orbit {c5 - co:.1f} (p={stats.chi2.sf(c5 - co, 4):.3g}); orbit+acc+jerk vs acc+jerk "
          f"{ccv - coc:.1f} (p={stats.chi2.sf(ccv - coc, 4):.3g}); TI A,B,F,G = {np.round(po[5:9], 3)} "
          f"+- {np.round(np.sqrt(np.diag(Co))[5:9], 3)}; a0 {a0:.3f} mas")
print(f"  DR4 TI A,B,F,G = {dr4.a_thiele_innes:.3f} {dr4.b_thiele_innes:.3f} {dr4.f_thiele_innes:.3f} "
      f"{dr4.g_thiele_innes:.3f}; a0 {dr4.semi_major_axis:.3f} +- {dr4.semi_major_axis_error:.3f}")

# (5) the complete DR4 model imposed (orbit TI + acceleration + jerk), only the 5 astrometric parameters refit;
#     both sign conventions of the colour-free model checked by flipping the orbit sign
print("\nComplete DR4 model imposed (5 astrometric parameters refit):")
for label, dd, ss in (("pipeline", d, sig), ("NSS mask + DR4 jitter", g, sig2)):
    Ao = de.design_orbit(dd, P, e, tp)[:, 5:]
    Ac = search.design_curv(dd)[:, 5:]
    ti = np.array([dr4.a_thiele_innes, dr4.b_thiele_innes, dr4.f_thiele_innes, dr4.g_thiele_innes])
    acc = np.array([dr4.acceleration_ra, dr4.acceleration_dec, dr4.derivative_acceleration_ra,
                    dr4.derivative_acceleration_dec])
    free = de.wls(np.column_stack([de.design5(dd), Ao, Ac]), dd.w.values, ss)[3]
    for so in (1, -1):
        for sa in (1, -1):
            imp = so * Ao @ ti + sa * Ac @ acc
            c = de.wls(de.design5(dd), dd.w.values - imp, ss)[3]
            print(f"  [{label}] orbit sign {so:+d}, acc sign {sa:+d}: chi2 {c:.1f} (free 13-par fit {free:.1f}, n={len(dd)})")
