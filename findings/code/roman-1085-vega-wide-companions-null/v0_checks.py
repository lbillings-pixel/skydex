"""Checks of the V0 W2 test before the primary zone is opened (advisor review 3). Uses no primary-zone source.

(a) Model W2 at Vega's distance for F146 = 22.0 ... 23.3: ATMO 2020 (CEQ, NEQ weak, NEQ strong) and Sonora Bobcat
    tracks at 0.40 / 0.45 / 0.70 Gyr, with the model's own F146 - J (model_colours.csv) and with 1.77. Compared with
    the empirical faintest W2 that V0 uses (reach.csv, T8-Y within 0.75 mag).
(b) Real-flux false exclusion: CatWISE sources with 15.0 <= W2 <= 16.1 at 10-25' (no cc_flags), with their
    catalogue W2 as the prediction, through the exact V0 rule (local q02 from n = 200 random fits).
(c) Injections: Gaussian PSFs (amplitude = flux x the empirical scale) at W2 = 15.33 and 16.09, at 150 random
    positions per ring from 3' to 15', through the same rule; local thresholds from n = 200 and n = 400 fits.

Usage: uv run --no-sync python tools/v0_checks.py data/unwise data/catwise/catwise_vega_085.csv data/groups data/ext outputs/phaseB outputs/phaseD
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

sys.path.insert(0, __file__.rsplit("tools", 1)[0] + "tools")
from footprints import EPOCH, vega_at  # noqa: E402
from masslim import DM, at_age, atmo, bobcat  # noqa: E402
from pilot_recovery import tp  # noqa: E402
from unwise_forced import EP_UNWISE, SIG_PX, Tiles, inv_tp, local_noise, psf  # noqa: E402

RINGS = [(3, 5), (5, 7.5), (7.5, 10), (10, 12.5), (12.5, 15)]


def model_w2(ext, mc):
    col = pd.read_csv(mc)
    col = col[col.logg == 4.5]
    models = {f"ATMO_{c}": (atmo(ext, c), c) for c in ("CEQ", "NEQ_weak", "NEQ_strong")}
    models["Bobcat"] = (bobcat(ext), "CEQ")
    rows = []
    for F146 in np.arange(22.0, 23.31, 0.1):
        for name, (m, chem) in models.items():
            cc = col[col.chem == chem].sort_values("teff")
            for age in (0.40, 0.45, 0.70):
                t = at_age(m, age)
                t = t[np.isfinite(t.MJ) & np.isfinite(t.MW2)].sort_values("MJ")
                for mode in ("model", "1.77"):
                    c146 = 1.77
                    for _ in range(3 if mode == "model" else 1):
                        MJ = F146 - c146 - DM
                        teff = np.interp(MJ, t.MJ, t.teff)
                        if mode == "model":
                            c146 = np.interp(teff, cc.teff, cc.F146_minus_JMKOvega)
                    MJ = F146 - c146 - DM
                    rows.append(dict(F146=round(F146, 2), model=name, age=age, c146=mode, teff=round(teff),
                                     W2=round(np.interp(MJ, t.MJ, t.MW2) + DM, 2)))
    return pd.DataFrame(rows)


def main():
    udir, cw_csv, gdir, ext, phaseb, out = sys.argv[1:7]
    L = []
    # (a)
    M = model_w2(ext, os.path.join(phaseb, "model_colours.csv"))
    M.to_csv(os.path.join(out, "v0_model_w2.csv"), index=False)
    R = pd.read_csv(os.path.join(phaseb, "reach.csv"))
    R = R[R.spt >= 28]
    emp = {f: R[(R.F146_at_vega - f).abs() <= 0.75].W2_at_vega.max() for f in sorted(M.F146.unique())}
    piv = M.groupby("F146").W2.agg(["min", "median", "max"])
    piv["V0_empirical_faintest"] = pd.Series(emp)
    piv["model_max_minus_V0"] = (piv["max"] - piv.V0_empirical_faintest).round(2)
    L.append("(a) model W2 at Vega's distance (min/median/max over 4 models x 3 ages x 2 F146-J choices) vs the "
             "empirical faintest W2 used by V0:\n" + piv.round(2).to_string())

    # shared setup as in unwise_forced.py
    vra, vdec = vega_at(EPOCH)
    vra_u, vdec_u = vega_at(EP_UNWISE)
    cw = pd.read_csv(cw_csv)
    G = pd.read_parquet(os.path.join(gdir, "grp_f146.parquet"))
    G = G[(G.ndet >= 3) & (G.mag < 21)]
    gra, gdec = inv_tp(G.x.values, G.y.values, vra, vdec)
    cwx, cwy = tp(cw.ra.values, cw.dec.values, vra, vdec)
    dup = np.isfinite(cKDTree(np.c_[G.x.values, G.y.values]).query(np.c_[cwx, cwy], distance_upper_bound=2.0)[0])
    T = Tiles(udir, np.r_[gra, cw.ra.values[~dup]], np.r_[gdec, cw.dec.values[~dup]])
    cw["x"], cw["y"] = tp(cw.ra.values, cw.dec.values, vra_u, vdec_u)
    cw["r"] = np.hypot(cw.x, cw.y) / 60
    cal = cw[(cw.r >= 15) & (cw.r < 25) & cw.w2mpro.between(13, 15) & (cw.cc_flags.astype(str).str.strip("0") == "")]
    scale = np.nanmedian(T.fit_radec(cal.ra.values, cal.dec.values) / 10 ** (-0.4 * (cal.w2mpro.values - 22.5)))
    rng = np.random.default_rng(20261212)

    # (b)
    c = cw[cw.w2mpro.between(15.0, 16.1) & (cw.r >= 10) & (cw.r < 25)
           & (cw.cc_flags.astype(str).str.strip("0") == "")].copy()
    c = c.sample(min(len(c), 600), random_state=1)
    med, q = local_noise(T, c.x.values, c.y.values, (vra_u, vdec_u), rng)
    f = T.fit_radec(c.ra.values, c.dec.values)
    c["meas"] = (f - med) / scale
    c["pred"] = 10 ** (-0.4 * (c.w2mpro - 22.5))
    c["excl"] = c.meas - c.pred < q / scale
    c["wbin"] = pd.cut(c.w2mpro, [15.0, 15.5, 16.1])
    tb = c.groupby("wbin", observed=True).agg(n=("excl", "size"), false_excl=("excl", "mean")).round(4)
    tb.to_csv(os.path.join(out, "v0_catwise_false_excl.csv"))
    L.append("(b) V0 false exclusion of real CatWISE sources (catalogue W2 as prediction), 10-25':\n" + tb.to_string())

    # (c)
    rows = []
    for a, b in RINGS:
        r = np.sqrt(rng.uniform(a * a, b * b, 150)) * 60
        th = rng.uniform(0, 2 * np.pi, 150)
        x, y = r * np.sin(th), r * np.cos(th)
        ra, dec = inv_tp(x, y, vra_u, vdec_u)
        noise = {n: local_noise(T, x, y, (vra_u, vdec_u), rng, n=n) for n in (200, 400)}
        for w2 in (15.33, 16.09):
            fl = 10 ** (-0.4 * (w2 - 22.5))
            meas = np.full(len(x), np.nan)
            for i in range(len(x)):
                best, k_best = -np.inf, None
                for k, (img, _, wcs, _, _) in enumerate(T.t):
                    px, py = wcs.all_world2pix(ra[i], dec[i], 0)
                    e = min(px, py, img.shape[1] - 1 - px, img.shape[0] - 1 - py)
                    if e > best:
                        best, k_best, pxy = e, k, (float(px), float(py))
                img = T.t[k_best][0]
                x0, y0 = int(round(pxy[0])), int(round(pxy[1]))
                ys, xs = np.mgrid[y0 - 12:y0 + 13, x0 - 12:x0 + 13]
                add = fl * scale * psf(xs, ys, *pxy)
                img[ys, xs] += add
                meas[i] = T.fit(k_best, *pxy)
                img[ys, xs] -= add
            for n, (med, q) in noise.items():
                m = (meas - med) / scale
                ok = np.isfinite(m) & np.isfinite(q)
                rows.append(dict(ring=f"{a}-{b}", W2_inj=w2, n_local=n, n=int(ok.sum()),
                                 false_excl=round(np.mean((m - fl < q / scale)[ok]), 4),
                                 meas_over_true_median=round(np.median(m[ok] / fl), 3)))
    tc = pd.DataFrame(rows)
    tc.to_csv(os.path.join(out, "v0_injection.csv"), index=False)
    L.append("(c) V0 false exclusion of injected companions (Gaussian PSF, SIG_PX=%.2f):\n" % SIG_PX
             + tc.to_string(index=False))
    txt = "\n\n".join(L)
    open(os.path.join(out, "v0_checks.txt"), "w", encoding="utf-8").write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
