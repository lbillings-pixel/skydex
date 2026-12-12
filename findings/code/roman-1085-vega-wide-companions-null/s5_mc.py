"""End-to-end completeness of the colour stage (S5, S6) for cold companions, and the S2 fail fraction (advisor review 3).
Uses synthetic F087/F062 membership only; no real colours of primary-zone sources.

S5/S6 Monte Carlo: random positions (uniform in area) in each stratum with F087 and F062 coverage >= 8; F146 on a grid
16.0-23.3. Each object gets F087 = F146 + c087 with c087 the bluest model prediction at that F146 (colour_rule.csv
c087_min) and, as a second case, the median model prediction; F062 = F146 + c062_min. For every covering exposure x
detector of a filter, a member is drawn: measured magnitude = true + N(0, sigma(m)), where sigma(m) is the median
within-group scatter of real groups (ndet >= 5) at that magnitude; detected with probability p_det(measured mag,
ring, on Vega's detector) from the leave-one-out recovery (recovery_<f>.csv). A vetoing group needs ndet >= 2; its
colour is the median of the detected members minus F146; the object passes S5 if no vetoing group or colour >=
cut087(F146) (and likewise S6 with 3.0). The chance-veto loss (chance_veto_groups.csv, ndet >= 2) is applied after.

S2 fail fraction: control-annulus groups passing S1 with ndet/ncov >= 0.9, by F146; all groups and Gaia-matched
(point sources) separately.

Usage: uv run --no-sync python tools/s5_mc.py data/groups data/gaia/gaia_dr3_vega_027.csv outputs/phaseB outputs/phaseD
"""
import os
import sys

import numpy as np
import pandas as pd
from matplotlib.path import Path
from scipy.spatial import cKDTree

sys.path.insert(0, __file__.rsplit("tools", 1)[0] + "tools")
from dev_checks import s1  # noqa: E402
from footprints import EPOCH, tangent, vega_at  # noqa: E402
from pilot_recovery import tp  # noqa: E402

STRATA = [(3, 5), (5, 10), (10, 15)]
NPOS = 300


def footprint_paths(foot, vra, vdec):
    out = []
    for _, r in foot.iterrows():
        v = [float(s) for s in r.s_region.split()]
        out.append(Path(np.array([tangent(v[k], v[k + 1], vra, vdec) for k in range(0, len(v), 2)]) * 3600))
    return out


def pdet_table(phaseb, flt):
    t = pd.read_csv(os.path.join(phaseb, f"recovery_{flt}.csv"))
    t["r_lo"] = t.rbin.str.extract(r"\(([\d.]+),").astype(float)
    t["r_hi"] = t.rbin.str.extract(r", ([\d.]+)\]").astype(float)
    t["m_lo"] = t.mbin.str.extract(r"\(([\d.]+),").astype(float)
    t["on"] = t.on_vega_det.astype(str) == "True"
    return t


def pdet(t, m, r, on):
    sub = t[(t.on == on) & (t.r_lo <= r) & (t.r_hi > r)].sort_values("m_lo")
    if sub.empty:
        sub = t[(t.on == on)].sort_values("m_lo")
    centres = sub.m_lo.values + 0.25
    return np.interp(m, centres, sub["mean"].values, left=sub["mean"].values[0], right=0.0)


def scatter_curve(gdir, flt):
    D = pd.read_parquet(os.path.join(gdir, f"det_{flt}.parquet"), columns=["mag", "g"])
    g = D.groupby("g").mag.agg(["median", "std", "size"])
    g = g[(g["size"] >= 5) & np.isfinite(g["std"])]
    bins = np.arange(16, 27, 0.5)
    s = g.groupby(pd.cut(g["median"], bins), observed=True)["std"].median()
    centres = np.array([iv.mid for iv in s.index])
    return centres, s.values


def main():
    gdir, gaia, phaseb, out = sys.argv[1:5]
    vra, vdec = vega_at(EPOCH)
    rng = np.random.default_rng(87)
    rule = pd.read_csv(os.path.join(phaseb, "colour_rule.csv"))
    rmod = pd.read_csv(os.path.join(phaseb, "colour_rule_models.csv"))
    cmed = rmod.groupby("F146").c087.median()
    veto = pd.read_csv(os.path.join(out, "..", "phaseB", "chance_veto_groups.csv"))
    feet, tabs, sc = {}, {}, {}
    for flt in ("f087", "f062"):
        foot = pd.read_csv(os.path.join(gdir, f"foot_{flt}.csv"))
        feet[flt] = (footprint_paths(foot, vra, vdec), foot.on_vega_det.values.astype(bool))
        tabs[flt] = pdet_table(phaseb, flt)
        sc[flt] = scatter_curve(gdir, flt)
    L = ["magnitude scatter of members (median within-group std) by magnitude:"]
    for flt in sc:
        L.append(f"  {flt}: " + ", ".join(f"{c:.2f}:{v:.3f}" for c, v in zip(*sc[flt])))
    grid = np.round(np.arange(16.0, 23.31, 0.25), 2)
    rows = []
    for a, b in STRATA:
        P, onv = [], []
        while len(P) < NPOS:
            r = np.sqrt(rng.uniform(a * a, b * b)) * 60
            th = rng.uniform(0, 2 * np.pi)
            p = np.array([r * np.sin(th), r * np.cos(th)])
            cov = {f: np.array([pa.contains_point(p) for pa in feet[f][0]]) for f in feet}
            if cov["f087"].sum() >= 8 and cov["f062"].sum() >= 8:
                P.append((p, cov))
        for F146 in grid:
            c087min = np.interp(F146, rule.F146, rule.c087_min)
            cut087 = np.interp(F146, rule.F146, rule.cut087)
            c062 = np.interp(F146, rule.F146, rule.c062_min)
            for case, c087 in (("bluest", c087min), ("median", np.interp(F146, cmed.index, cmed.values))):
                passed = 0
                for p, cov in P:
                    rr = np.hypot(*p) / 60
                    ok = True
                    for flt, col, cut in (("f087", c087, cut087), ("f062", c062, 3.0)):
                        idx = np.where(cov[flt])[0]
                        true = F146 + col
                        meas = true + rng.normal(0, np.interp(true, *sc[flt]), len(idx))
                        on = feet[flt][1][idx]
                        pd_ = np.where(on, pdet(tabs[flt], meas, rr, True), pdet(tabs[flt], meas, rr, False))
                        det = rng.uniform(size=len(idx)) < pd_
                        if det.sum() >= 2 and np.median(meas[det]) - F146 < cut:
                            ok = False
                            break
                    passed += ok
                ring = f"{a}-{b}"
                pv = 1.0
                for flt in ("f087", "f062"):
                    pv *= 1 - veto[(veto["filter"] == flt) & (veto.ndet_min == 2)][ring].item()
                rows.append(dict(stratum=ring, F146=F146, colour=case, c087=round(c087, 2), cut087=round(cut087, 2),
                                 pass_mc=round(passed / NPOS, 3), pass_with_chance_veto=round(passed / NPOS * pv, 3)))
    M = pd.DataFrame(rows)
    M.to_csv(os.path.join(out, "s5_mc.csv"), index=False)
    piv = M.pivot_table(index="F146", columns=["stratum", "colour"], values="pass_with_chance_veto")
    L.append("S5+S6 pass fraction (incl. chance veto) for cold companions, by stratum and model colour case:\n"
             + piv.to_string())

    # S2 fail fraction
    G = pd.read_parquet(os.path.join(gdir, "grp_f146.parquet"))
    C = G[(G.r_arcmin >= 10) & (G.r_arcmin < 15) & s1(G) & (G.ndet / G.ncov.clip(lower=1) >= 0.9)].copy()
    C["s2_fail"] = ~((C.frac_ext < 0.5) & ((C.psf_flags_med == 0) | (C.mag < 16.5)))
    ga = pd.read_csv(gaia)
    dt = EPOCH - ga.ref_epoch
    gx, gy = tp((ga.ra + ga.pmra.fillna(0) * dt / 3.6e6 / np.cos(np.radians(ga.dec))).values,
                (ga.dec + ga.pmdec.fillna(0) * dt / 3.6e6).values, vra, vdec)
    C["gaia"] = np.isfinite(cKDTree(np.c_[gx, gy]).query(C[["x", "y"]].values, distance_upper_bound=0.3)[0])
    C["mbin"] = pd.cut(C.mag, np.arange(14, 25.1, 1.0))
    s2 = C.groupby("mbin", observed=True).agg(n_all=("s2_fail", "size"), fail_all=("s2_fail", "mean"))
    s2g = C[C.gaia].groupby("mbin", observed=True).agg(n_gaia=("s2_fail", "size"), fail_gaia=("s2_fail", "mean"))
    s2 = s2.join(s2g).round(3)
    s2.to_csv(os.path.join(out, "s2_fail.csv"))
    L.append("S2 fail fraction, control groups passing S1 with ndet/ncov >= 0.9 (all; Gaia-matched point sources):\n"
             + s2.to_string())
    txt = "\n\n".join(L)
    open(os.path.join(out, "s5_mc.txt"), "w", encoding="utf-8").write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
