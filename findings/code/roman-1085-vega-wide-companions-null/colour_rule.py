"""Magnitude-dependent colour rule. At Vega's known distance an object's F146 fixes its Teff (per model and age),
and Teff fixes its predicted F087 - F146 and F062 - F146.

For F146 = 16.0 ... 25.0 (0.25 steps), for each model family (ATMO CEQ / NEQ weak / NEQ strong; Bobcat for Teff only,
with ATMO CEQ colours) and age 0.40 / 0.45 / 0.70 Gyr:
  M_J = F146 - (F146 - J) - DM, where F146 - J is the model's own value at that Teff (iterated twice);
  Teff from the evolutionary track at that age; colours from model_colours.csv at log g 4.5 (interpolated in Teff).
The rule is c_min(F146) = min over models/ages of the predicted colour, minus 0.3 mag (margin for model error),
capped at 2.0 (the original pre-registered cut) where the prediction is redder.
Also: the chance-veto rate when the veto requires an F087 / F062 group with ndet >= 2 (instead of any detection).

Usage: uv run --no-sync python tools/colour_rule.py data/ext outputs/phaseB/model_colours.csv data/groups outputs/phaseB
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

sys.path.insert(0, __file__.rsplit("tools", 1)[0] + "tools")
from dev_checks import coverage_count, s1, s2  # noqa: E402
from footprints import EPOCH, vega_at  # noqa: E402
from masslim import DM, at_age, atmo, bobcat  # noqa: E402


def main():
    ext, mc, gdir, out = sys.argv[1:5]
    col = pd.read_csv(mc)
    col = col[col.logg == 4.5]
    models = {f"ATMO_{c}": (atmo(ext, c), c) for c in ("CEQ", "NEQ_weak", "NEQ_strong")}
    models["Bobcat"] = (bobcat(ext), "CEQ")
    rows = []
    for F146 in np.arange(16.0, 25.01, 0.25):
        for name, (m, chem) in models.items():
            cc = col[col.chem == chem].sort_values("teff")
            for age in (0.40, 0.45, 0.70):
                t = at_age(m, age)
                t = t[np.isfinite(t.MJ) & (t.MJ > 0)].sort_values("MJ")
                c146 = 1.77
                for _ in range(3):
                    MJ = F146 - c146 - DM
                    if not (t.MJ.min() < MJ < t.MJ.max()):
                        teff = np.nan
                        break
                    teff = np.interp(MJ, t.MJ, t.teff)
                    c146 = np.interp(teff, cc.teff, cc.F146_minus_JMKOvega)
                if np.isfinite(teff):
                    rows.append(dict(F146=F146, model=name, age=age, teff=round(teff),
                                     c087=np.interp(teff, cc.teff, cc.F087_minus_F146),
                                     c062=np.interp(teff, cc.teff, cc.F062_minus_F146)))
    t = pd.DataFrame(rows)
    rule = t.groupby("F146").agg(teff_min=("teff", "min"), teff_max=("teff", "max"), c087_min=("c087", "min"),
                                 c062_min=("c062", "min")).reset_index()
    rule["cut087"] = np.minimum(rule.c087_min - 0.3, 2.0).round(2)
    rule["cut062"] = np.minimum(rule.c062_min - 0.3, 3.0).round(2)
    rule.to_csv(os.path.join(out, "colour_rule.csv"), index=False)
    t.to_csv(os.path.join(out, "colour_rule_models.csv"), index=False)
    print(rule.round(2).to_string(index=False))

    # chance veto with group-level veto (ndet >= 2)
    vra, vdec = vega_at(EPOCH)
    G = pd.read_parquet(os.path.join(gdir, "grp_f146.parquet"))
    base = G[s1(G) & s2(G) & (G.r_arcmin >= 3) & (G.r_arcmin < 15)]
    res = []
    for flt in ("f087", "f062"):
        g2 = pd.read_parquet(os.path.join(gdir, f"grp_{flt}.parquet"))
        foot = pd.read_csv(os.path.join(gdir, f"foot_{flt}.csv"))
        for kmin in (1, 2, 3):
            gg = g2[g2.ndet >= kmin]
            td = cKDTree(gg[["x", "y"]].values)
            for sx, sy in ((3, 0), (-3, 0), (0, 3), (0, -3)):
                P = np.c_[base.x.values + sx, base.y.values + sy]
                hit = np.array([len(h) > 0 for h in td.query_ball_point(P, 0.4)])
                cov = coverage_count(foot, P, vra, vdec)
                rr = np.hypot(P[:, 0], P[:, 1]) / 60
                for a, b in ((3, 5), (5, 10), (10, 15)):
                    k = (rr >= a) & (rr < b) & (cov >= 8)
                    res.append(dict(filter=flt, ndet_min=kmin, ring=f"{a}-{b}", p=hit[k].mean()))
    tv = pd.DataFrame(res).groupby(["filter", "ndet_min", "ring"]).p.mean().round(4).unstack()
    tv.to_csv(os.path.join(out, "chance_veto_groups.csv"))
    print("\nchance veto (random point within 0.4\" of a group with ndet >= k):")
    print(tv.to_string())


if __name__ == "__main__":
    main()
