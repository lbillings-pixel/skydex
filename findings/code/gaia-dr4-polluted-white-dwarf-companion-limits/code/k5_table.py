"""K5 / advisor point 2: every S40 star with a DR4 NSS solution: DR4 solution, our blind statistics and detection,
and a fixed-period test on our pipeline data (DR4 P, e, t_periastron fixed; Thiele-Innes refit; dchi2 vs the
5-parameter model ~ chi2_4 with no look-elsewhere penalty). Also our Thiele-Innes a0 vs DR4 a0.
For acceleration solutions: our curvature dchi2 and acceleration vs DR4. Writes out/s40_k5.csv."""
import json

import numpy as np
import pandas as pd
from scipy import stats

import dr4epoch as de
import search

s = pd.read_csv("data/s40.csv", dtype={"source_id": "int64"}).set_index("source_id")
st = pd.read_csv("out/s40_stars.csv", dtype={"source_id": "int64"}).set_index("source_id")
res = json.load(open("out/s40_results.json"))
nm = pd.read_csv("data/noise_model.csv")
tb = pd.read_csv("raw/k5/two_body.csv", dtype={"source_id": "int64"})
ac = pd.read_csv("raw/k5/accel.csv", dtype={"source_id": "int64"})
mo = pd.read_csv("raw/k5/multi.csv", dtype={"source_id": "int64"})


def s_of_G(G):
    k = int(np.clip(np.searchsorted(nm.g_hi.values, G, side="right"), 0, len(nm) - 1))
    return float(nm.s_G.values[k])


rows = []
ids = s[s.nss_types.notna()].index
for sid in ids:
    x, y = s.loc[sid], st.loc[sid]
    d, sig, _ = search.prepare(f"data/ep/ep_{sid}.csv", s_of_G(x.phot_g_mean_mag))
    c5 = de.wls(de.design5(d), d.w.values, sig)[3]
    base = dict(source_id=sid, name=x.WDJ_Name, SpT=x.SpT, polluted=bool(x.polluted), G=round(x.phot_g_mean_mag, 2),
                plx=round(x.parallax, 1), comment=str(x.comment)[:40] if pd.notna(x.comment) else "",
                dorb=y.dorb, dorb_rs=y.dorb_rs, dcurv=y.dcurv, dcurv_rs=y.dcurv_rs, P_blind=y.P_best,
                detected=bool((y.dorb_rs > res["T_orb"]) or (y.dcurv_rs > res["T_curv"])))
    sols = []
    for t, kind in ((tb, "orbit"), (mo, "orbit")):
        for r in t[t.source_id == sid].itertuples():
            sols.append((kind, r))
    for r in ac[ac.source_id == sid].itertuples():
        sols.append(("accel", r))
    for kind, r in sols:
        row = dict(base, solution_type=r.solution_type, significance=getattr(r, "significance", np.nan))
        if kind == "orbit":
            P, e = r.period, (r.eccentricity if np.isfinite(r.eccentricity) else 0.0)
            tp = (r.t_periastron if np.isfinite(r.t_periastron) else 0.0) / 365.25
            p, C, _, co = de.wls(de.design_orbit(d, P, e, tp), d.w.values, sig)
            a0 = de.thiele_innes_to_campbell(*p[5:9])[0]
            dchi = c5 - co
            row.update(P_dr4=P, e_dr4=e, a0_dr4=r.semi_major_axis, a0_dr4_err=r.semi_major_axis_error,
                       a0_ours_at_P=a0, dchi2_fixedP=dchi, p_fixedP=stats.chi2.sf(dchi, 4),
                       snr_dr4=r.semi_major_axis / r.semi_major_axis_error if r.semi_major_axis_error else np.nan)
        else:
            row.update(acc_dr4=np.hypot(r.acceleration_ra, r.acceleration_dec))
        rows.append(row)
out = pd.DataFrame(rows)
out.to_csv("out/s40_k5.csv", index=False)
pd.set_option("display.width", 320)
pd.set_option("display.max_colwidth", 30)
cols = ["name", "SpT", "polluted", "G", "plx", "solution_type", "significance", "P_dr4", "e_dr4", "a0_dr4", "a0_dr4_err",
        "a0_ours_at_P", "dchi2_fixedP", "p_fixedP", "dorb_rs", "dcurv_rs", "P_blind", "detected", "comment"]
print(out[[c for c in cols if c in out]].round(3).sort_values(["detected", "polluted"]).to_string(index=False))
u = out.drop_duplicates("source_id")
print("stars", len(u), "detected", int(u.detected.sum()), "| polluted", int(u.polluted.sum()), "detected",
      int(u[u.polluted].detected.sum()))
