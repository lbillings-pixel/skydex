"""Development checks before the search (pre-registration amendment 1). No colours of real sources are computed.

(a) Selection on real point sources: Gaia DR3 sources (propagated to 2026.93 where a proper motion exists) are matched
    to F146 groups within 0.3"; per ring and Gaia G bin, the fractions matched, passing S1 and passing S1+S2.
(b) Spikes: perpendicular distance of S1 groups (and S1+S2 groups) at 3-15' to the nearest of Vega's 12 spike rays;
    counts per 0.25" bin out to 12", per ring, against the flat expectation (median of 6-12"). Also the same around
    Gaia stars with G < 14 (rays at the same 12 PAs, 2-60" from the star).
(c) Chance veto: S1+S2 F146 group positions shifted by 3" in four directions; fraction with any F087 (F062) detection
    within 0.4", among shifted positions covered by >= 8 F087 (F062) exposures.

Usage: uv run --no-sync python tools/dev_checks.py data/groups data/gaia/gaia_dr3_vega_027.csv outputs/phaseB/spike_pa.csv outputs/phaseB
"""
import os
import sys

import numpy as np
import pandas as pd
from matplotlib.path import Path
from scipy.spatial import cKDTree

sys.path.insert(0, __file__.rsplit("tools", 1)[0] + "tools")
from footprints import EPOCH, tangent, vega_at  # noqa: E402
from pilot_recovery import tp  # noqa: E402

RINGS = [(3, 5), (5, 10), (10, 15)]


def s1(g):
    return (g.ndet >= 3) & (g.ndet / g.ncov.clip(lower=1) >= 0.5) & (g.nvega >= 2)


def s2(g):
    return (g.frac_ext < 0.5) & (g.psf_flags_med == 0)


def coverage_count(foot, P, vra, vdec):
    n = np.zeros(len(P), int)
    for _, r in foot.iterrows():
        v = [float(s) for s in r.s_region.split()]
        poly = np.array([tangent(v[k], v[k + 1], vra, vdec) for k in range(0, len(v), 2)]) * 3600
        n += Path(poly).contains_points(P)
    return n


def perp(x, y, pas, rmin=0.0, rmax=np.inf):
    """distance (arcsec) to the nearest ray from the origin at the given PAs, counting only along-ray distance in range."""
    best = np.full(len(x), np.inf)
    for th in np.radians(pas):
        ux, uy = np.sin(th), np.cos(th)
        along = x * ux + y * uy
        d = np.abs(x * uy - y * ux)
        ok = (along > rmin) & (along < rmax)
        best = np.where(ok & (d < best), d, best)
    return best


def main():
    gdir, gaia_csv, spk, out = sys.argv[1:5]
    vra, vdec = vega_at(EPOCH)
    G = pd.read_parquet(os.path.join(gdir, "grp_f146.parquet"))
    G["s1"] = s1(G)
    G["s12"] = G.s1 & s2(G)
    pas = pd.read_csv(spk).pa_center.values
    lines = []

    # (a) Gaia
    ga = pd.read_csv(gaia_csv)
    dt = EPOCH - ga.ref_epoch
    dec = ga.dec + ga.pmdec.fillna(0) * dt / 3.6e6
    ra = ga.ra + ga.pmra.fillna(0) * dt / 3.6e6 / np.cos(np.radians(ga.dec))
    gx, gy = tp(ra.values, dec.values, vra, vdec)
    ga["x"], ga["y"] = gx, gy
    ga["r"] = np.hypot(gx, gy) / 60
    tree = cKDTree(G[["x", "y"]].values)
    dd, ii = tree.query(ga[["x", "y"]].values, distance_upper_bound=0.3)
    m = np.isfinite(dd)
    ga["matched"] = m
    ga["s1"] = False
    ga["s12"] = False
    ga.loc[m, "s1"] = G.s1.values[ii[m]]
    ga.loc[m, "s12"] = G.s12.values[ii[m]]
    ga.loc[m, "F146"] = G.mag.values[ii[m]]
    ga["gbin"] = pd.cut(ga.phot_g_mean_mag, [8, 12, 14, 16, 17, 18, 19, 20, 21, 22])
    ga["ring"] = pd.cut(ga.r, [3, 5, 10, 15])
    ga["off_spike"] = perp(gx, gy, pas) > 2.0
    ta = ga[ga.ring.notna()].groupby(["ring", "gbin"], observed=True).agg(
        n=("matched", "size"), f_matched=("matched", "mean"), f_s1=("s1", "mean"), f_s12=("s12", "mean"),
        F146_med=("F146", "median")).round(3)
    ta.to_csv(os.path.join(out, "dev_gaia_selection.csv"))
    lines.append("(a) Gaia DR3 sources: fraction matched to an F146 group, passing S1, passing S1+S2\n" + ta.to_string())

    # (b) spikes around Vega
    sel = G[(G.r_arcmin >= 3) & (G.r_arcmin < 15)].copy()
    sel["dperp"] = perp(sel.x.values, sel.y.values, pas)
    bins = np.arange(0, 12.01, 0.25)
    tb = []
    for (a, b) in RINGS:
        for lab, msk in (("S1", sel.s1), ("S1+S2", sel.s12)):
            s = sel[(sel.r_arcmin >= a) & (sel.r_arcmin < b) & msk]
            h, _ = np.histogram(s.dperp, bins)
            flat = np.median(h[bins[:-1] >= 6])
            for lo, n in zip(bins[:-1], h):
                tb.append(dict(ring=f"{a}-{b}", sel=lab, d_lo=lo, n=n, ratio=round(n / max(flat, 1), 2)))
    tb = pd.DataFrame(tb)
    tb.to_csv(os.path.join(out, "dev_spike_perp.csv"), index=False)
    piv = tb[tb.d_lo < 5].pivot_table(index="d_lo", columns=["ring", "sel"], values="ratio")
    lines.append("(b) excess of groups near Vega's spike rays (count / flat level at 6-12\"), first 5\":\n" + piv.to_string())

    # (b2) spikes around bright Gaia stars
    bright = ga[(ga.phot_g_mean_mag < 14) & (ga.r > 2) & (ga.r < 16)]
    near = G[(G.r_arcmin >= 2.5) & (G.r_arcmin < 16)]
    t2 = cKDTree(near[["x", "y"]].values)
    rows = []
    for _, s in bright.iterrows():
        idx = t2.query_ball_point([s.x, s.y], 60)
        if not idx:
            continue
        sub = near.iloc[idx]
        dx, dy = sub.x.values - s.x, sub.y.values - s.y
        rr = np.hypot(dx, dy)
        d = perp(dx, dy, pas, rmin=2)
        for lab, msk in (("S1", sub.s1.values), ("S1+S2", sub.s12.values)):
            for a, b in ((2, 10), (10, 30), (30, 60)):
                k = msk & (rr >= a) & (rr < b)
                rows.append(dict(gmag=s.phot_g_mean_mag, sel=lab, r=f"{a}-{b}", n_within1=(d[k] < 1).sum(),
                                 n_1to3=((d[k] >= 1) & (d[k] < 3)).sum(), n_total=k.sum()))
    t3 = pd.DataFrame(rows)
    t3["gbin"] = pd.cut(t3.gmag, [0, 10, 12, 14])
    t3s = t3.groupby(["gbin", "sel", "r"], observed=True)[["n_within1", "n_1to3", "n_total"]].sum()
    t3s.to_csv(os.path.join(out, "dev_star_spikes.csv"))
    lines.append(f"(b2) groups along spike rays of {len(bright)} Gaia stars G<14 (within 1\" vs 1-3\" of a ray; equal "
                 "area per arcsec of width would give n_within1 ~ n_1to3/2 if no excess):\n" + t3s.to_string())

    # (c) chance veto
    base = G[G.s12 & (G.r_arcmin >= 3) & (G.r_arcmin < 15)]
    res = []
    for flt in ("f087", "f062"):
        D = pd.read_parquet(os.path.join(gdir, f"det_{flt}.parquet"), columns=["x", "y"])
        foot = pd.read_csv(os.path.join(gdir, f"foot_{flt}.csv"))
        td = cKDTree(D[["x", "y"]].values)
        for sx, sy in ((3, 0), (-3, 0), (0, 3), (0, -3)):
            P = np.c_[base.x.values + sx, base.y.values + sy]
            hit = np.array([len(h) > 0 for h in td.query_ball_point(P, 0.4)])
            cov = coverage_count(foot, P, vra, vdec)
            rr = np.hypot(P[:, 0], P[:, 1]) / 60
            for a, b in RINGS:
                k = (rr >= a) & (rr < b) & (cov >= 8)
                res.append(dict(filter=flt, shift=f"{sx},{sy}", ring=f"{a}-{b}", n=int(k.sum()),
                                p_veto=round(hit[k].mean(), 4) if k.sum() else np.nan))
    tc = pd.DataFrame(res).groupby(["filter", "ring"]).agg(n=("n", "sum"), p_veto=("p_veto", "mean")).round(4)
    tc.to_csv(os.path.join(out, "dev_chance_veto.csv"))
    lines.append("(c) chance of an unrelated detection within 0.4\" of a random point (shifted S1+S2 positions):\n"
                 + tc.to_string())
    txt = "\n\n".join(lines)
    open(os.path.join(out, "dev_checks.txt"), "w", encoding="utf-8").write(txt)
    print(txt)


if __name__ == "__main__":
    main()
