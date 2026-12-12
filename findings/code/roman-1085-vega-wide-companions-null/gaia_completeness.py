"""Empirical S1 / S1+S2 pass rate of real point sources inside the effective search area (advisor review 4).

Gaia DR3 sources with a 5- or 6-parameter astrometric solution (parallax not null), propagated to 2026.93, that lie in
the effective area of each ring (outside the Vega spike-ray mask and mask M2, F146 coverage >= 3, F087 and F062
coverage >= 8). For each ring and Gaia G bin: fraction with an F146 group within 0.3", passing S1, passing S1+S2 (S2
as in run_selection.py). The median F146 of matched groups is given per bin.

Usage: uv run --no-sync python tools/gaia_completeness.py data/groups data/gaia/gaia_dr3_vega_027.csv outputs/phaseB outputs/phaseD
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

sys.path.insert(0, __file__.rsplit("tools", 1)[0] + "tools")
from dev_checks import coverage_count, perp, s1  # noqa: E402
from footprints import EPOCH, vega_at  # noqa: E402
from pilot_recovery import tp  # noqa: E402
from run_selection import bright_star_xy  # noqa: E402

RINGS = [(3, 5), (5, 7.5), (7.5, 10), (10, 15)]


def main():
    gdir, gaia, phaseb, out = sys.argv[1:5]
    vra, vdec = vega_at(EPOCH)
    G = pd.read_parquet(os.path.join(gdir, "grp_f146.parquet"))
    G["s1"] = s1(G)
    G["s12"] = G.s1 & (G.frac_ext < 0.5) & ((G.psf_flags_med == 0) | (G.mag < 16.5))
    ga = pd.read_csv(gaia)
    ga = ga[ga.parallax.notna()].copy()
    dt = EPOCH - ga.ref_epoch
    ga["x"], ga["y"] = tp((ga.ra + ga.pmra * dt / 3.6e6 / np.cos(np.radians(ga.dec))).values,
                          (ga.dec + ga.pmdec * dt / 3.6e6).values, vra, vdec)
    ga["r"] = np.hypot(ga.x, ga.y) / 60
    ga = ga[(ga.r >= 3) & (ga.r < 15)].copy()
    P = ga[["x", "y"]].values
    pas = pd.read_csv(os.path.join(phaseb, "spike_pa.csv")).pa_center.values
    bx, by = bright_star_xy(gaia)
    near = np.array([len(h) > 0 for h in cKDTree(np.c_[bx, by]).query_ball_point(P, 10.0)])
    cov = {f: coverage_count(pd.read_csv(os.path.join(gdir, f"foot_{f}.csv")), P, vra, vdec)
           for f in ("f146", "f087", "f062")}
    eff = (perp(P[:, 0], P[:, 1], pas) > 2.0) & ~near & (cov["f146"] >= 3) & (cov["f087"] >= 8) & (cov["f062"] >= 8)
    ga = ga[eff & (ga.phot_g_mean_mag >= 14)].copy()  # G < 14 stars are themselves inside mask M2
    d, i = cKDTree(G[["x", "y"]].values).query(ga[["x", "y"]].values, distance_upper_bound=0.3)
    m = np.isfinite(d)
    ii = np.minimum(i, len(G) - 1)
    ga["matched"] = m
    ga["s1"] = m & G.s1.values[ii]
    ga["s12"] = m & G.s12.values[ii]
    ga["F146"] = np.where(m, G.mag.values[ii], np.nan)
    ga["ring"] = pd.cut(ga.r, [a for a, _ in RINGS] + [15], labels=[f"{a}-{b}" for a, b in RINGS], right=False)
    ga["gbin"] = pd.cut(ga.phot_g_mean_mag, [14, 16, 17, 18, 19, 20, 21, 22])
    t = ga.groupby(["ring", "gbin"], observed=True).agg(n=("matched", "size"), f_matched=("matched", "mean"),
                                                         f_s1=("s1", "mean"), f_s12=("s12", "mean"),
                                                         F146_med=("F146", "median")).round(3)
    tot = ga[ga.phot_g_mean_mag.between(16, 21)].groupby("ring", observed=True).agg(
        n=("matched", "size"), f_matched=("matched", "mean"), f_s1=("s1", "mean"), f_s12=("s12", "mean")).round(3)
    t.to_csv(os.path.join(out, "gaia_completeness.csv"))
    tot.to_csv(os.path.join(out, "gaia_completeness_total.csv"))
    txt = ("Gaia DR3 sources with astrometric solutions inside the effective area, by ring and G:\n" + t.to_string()
           + "\n\nG 16-21 combined:\n" + tot.to_string())
    open(os.path.join(out, "gaia_completeness.txt"), "w", encoding="utf-8").write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
