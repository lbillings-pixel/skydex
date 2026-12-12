"""Control annulus (10-15'), pre-registration amendment 1 A1: what are the survivors?

For each survivor of run_selection.py --zone control:
  - how it passed S5/S6 (undetected vs colour);
  - CatWISE2020 within 2" of (i) its Roman position (stationary background) and (ii) its position moved to the
    CatWISE epoch 2015.4 with Vega's proper motion (comoving); W1-W2 and W2 of the match;
  - Gaia DR3 within 1" (propagated to 2026.93);
  - chance-match rates from the same Roman positions shifted by 6" in 8 directions.
Also the survivor magnitude distribution against all S1+S2 point sources in the annulus.

Usage: uv run --no-sync python tools/control_check.py outputs/phaseD/survivors_control.csv data/catwise/catwise_vega_085.csv data/gaia/gaia_dr3_vega_027.csv outputs/phaseD
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

sys.path.insert(0, __file__.rsplit("tools", 1)[0] + "tools")
from footprints import EPOCH, PMDEC, PMRA, vega_at  # noqa: E402
from pilot_recovery import tp  # noqa: E402

CW_EPOCH = 2015.4


def match(tree, P, rad):
    d, i = tree.query(P, distance_upper_bound=rad)
    return np.isfinite(d), np.minimum(i, tree.n - 1), d


def main():
    surv, cw_csv, gaia_csv, out = sys.argv[1:5]
    vra, vdec = vega_at(EPOCH)
    S = pd.read_csv(surv)
    cw = pd.read_csv(cw_csv)
    cw["x"], cw["y"] = tp(cw.ra.values, cw.dec.values, vra, vdec)
    cw["w12"] = cw.w1mpro - cw.w2mpro
    tc = cKDTree(cw[["x", "y"]].values)
    ga = pd.read_csv(gaia_csv)
    dt = EPOCH - ga.ref_epoch
    ga["x"], ga["y"] = tp((ga.ra + ga.pmra.fillna(0) * dt / 3.6e6 / np.cos(np.radians(ga.dec))).values,
                          (ga.dec + ga.pmdec.fillna(0) * dt / 3.6e6).values, vra, vdec)
    tg = cKDTree(ga[["x", "y"]].values)

    S["s5_how"] = np.where(S.ndet_f087 == 0, "undetected", "colour")
    S["s6_how"] = np.where(S.ndet_f062 == 0, "undetected", "colour")
    P0 = S[["x", "y"]].values
    shift = np.array([PMRA, PMDEC]) * (CW_EPOCH - EPOCH) / 1000.0  # arcsec, tangent-plane approx
    m0, i0, d0 = match(tc, P0, 2.0)
    m1, i1, d1 = match(tc, P0 + shift, 2.0)
    S["cw_stat"] = m0
    S["cw_stat_w2"] = np.where(m0, cw.w2mpro.values[i0], np.nan)
    S["cw_stat_w12"] = np.where(m0, cw.w12.values[i0], np.nan)
    S["cw_stat_cc"] = np.where(m0, cw.cc_flags.astype(str).values[i0], "")
    S["cw_comov"] = m1
    S["cw_comov_w2"] = np.where(m1, cw.w2mpro.values[i1], np.nan)
    S["cw_comov_w12"] = np.where(m1, cw.w12.values[i1], np.nan)
    mg, ig, _ = match(tg, P0, 1.0)
    S["gaia"] = mg
    S["gaia_G"] = np.where(mg, ga.phot_g_mean_mag.values[ig], np.nan)
    S["gaia_plx"] = np.where(mg, ga.parallax.values[ig], np.nan)
    S["gaia_pm"] = np.where(mg, np.hypot(ga.pmra.values[ig], ga.pmdec.values[ig]), np.nan)
    S.to_csv(os.path.join(out, "control_survivors_checked.csv"), index=False)

    rates = []
    for k in range(8):
        th = np.radians(45 * k + 22.5)
        P = P0 + 6.0 * np.array([np.sin(th), np.cos(th)])
        rates.append(dict(dir=k, cw=match(tc, P, 2.0)[0].mean(), gaia=match(tg, P, 1.0)[0].mean()))
    rates = pd.DataFrame(rates)

    L = []
    for lst in ("primary", "secondary"):
        s = S[S.list == lst]
        L.append(f"== {lst} list: {len(s)} survivors ==")
        L.append("S5 passed by: " + s.s5_how.value_counts().to_dict().__repr__() + "; S6 passed by: "
                 + s.s6_how.value_counts().to_dict().__repr__())
        L.append(f"F146 quantiles (10/50/90): {np.round(s.mag.quantile([.1, .5, .9]).values, 2)}")
        L.append(f"ncov_f087 quantiles: {s.ncov_f087.quantile([.1, .5, .9]).values}")
        L.append(f"CatWISE within 2\" (stationary): {s.cw_stat.sum()} ; (comoving shift {np.round(shift, 2)}\"): "
                 f"{s.cw_comov.sum()} ; Gaia within 1\": {s.gaia.sum()}")
        if s.cw_stat.any():
            L.append("  stationary matches: W2 median %.2f, W1-W2 median %.2f, W1-W2 > 1.0: %d" % (
                s.cw_stat_w2.median(), s.cw_stat_w12.median(), (s.cw_stat_w12 > 1.0).sum()))
    L.append(f"chance rates (positions shifted 6\"): CatWISE {rates.cw.mean():.3f} (range {rates.cw.min():.3f}-"
             f"{rates.cw.max():.3f}), Gaia {rates.gaia.mean():.3f}")
    p = S[S.list == "primary"]
    cols = ["mag", "ndet", "ncov", "frac_ext", "r_arcmin", "ncov_f087", "mag_f087", "ndet_f087", "ncov_f062",
            "mag_f062", "cw_stat", "cw_stat_w2", "cw_stat_w12", "cw_comov", "gaia", "gaia_G", "gaia_plx", "gaia_pm"]
    L.append("\nprimary-list control survivors:\n" + p[cols].round(2).sort_values("mag").to_string(index=False))
    txt = "\n".join(L)
    open(os.path.join(out, "control_check.txt"), "w", encoding="utf-8").write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
