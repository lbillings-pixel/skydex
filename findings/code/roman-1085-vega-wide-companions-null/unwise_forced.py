"""unWISE (neo7 full depth) W2 forced photometry near Vega: depth per ring, positive control, survivors.

Flux at a position: weighted least squares (invvar) over pixels within 7 px (19") of a Gaussian PSF (FWHM 6.4") at
the target, a plane, and a Gaussian PSF at every neighbour within 9 px. Neighbours are Roman F146 groups with
ndet >= 3 and F146 < 21 (positions at 2026.93) plus all CatWISE2020 sources not within 2" of one of those. Neighbours
within 2" of the target position (and, for the comoving fit, of the object's Roman position) are left out.
Fluxes are in Vega nanomaggies (unWISE zero point 22.5) times an empirical scale fixed on CatWISE sources with
13 <= W2 <= 15 and no cc_flags at 15-25' from Vega (outside the Roman search zone).

(1) Noise per ring: fits at 600 random positions per ring. Median (bias), robust sigma (1.4826 MAD), and the
    empirical 2nd percentile q02 of (flux - median), which sets the exclusion threshold in (3).
(2) Positive control: CatWISE sources with 14.5 <= W2 <= 15.5 at 10-15' and 15-25': fraction above 3 sigma and the
    scatter of measured minus catalogue W2.
(1b) Local noise: Vega's W2 spikes and halo make the noise vary with position, so every test uses the local noise
    distribution: fits at 200 random positions 20-90" from the position. Local median (bias) and local q02.
    Depth map: for 150 random positions per ring, the W2 that sits at the local threshold (W2_thr = 22.5 - 2.5 log10
    (-q02_local)), and the fraction of positions where W2_thr is fainter than 15.33 and 16.09 (the faintest predicted
    W2 for F146 >= 22.5 and 22.0-22.5).
(3) Survivors: locally bias-corrected flux at the Roman position (stationary) and at the position a comoving object
    had at 2015.5. Predicted W2 of a cold companion with that F146: the faintest W2 among the empirical T8-Y dwarfs at
    Vega's distance within 0.75 mag in F146 (reach.csv; conservative). Verdict:
      excluded   if flux_comov - flux_pred < q02_local   (a real companion is excluded with probability ~2%)
      consistent otherwise.

Usage: uv run --no-sync python tools/unwise_forced.py data/unwise data/catwise/catwise_vega_085.csv data/groups outputs/phaseB/reach.csv <survivors.csv> <outdir>
"""
import gzip
import os
import sys

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.spatial import cKDTree

sys.path.insert(0, __file__.rsplit("tools", 1)[0] + "tools")
from footprints import EPOCH, PMDEC, PMRA, vega_at  # noqa: E402
from pilot_recovery import tp  # noqa: E402

TILES = ["unwise-2787p393-w2", "unwise-2785p378-w2"]  # Vega's tile ends 11.8' south of Vega; the second covers south
PIX = 2.75
SIG_PX = 6.4 / PIX / 2.3548
RAD = 7
NB_RAD = 9
EXCL = 2.0 / PIX
EP_UNWISE = 2015.5
RINGS = [(3, 5), (5, 7.5), (7.5, 10), (10, 12.5), (12.5, 15), (15, 25)]
Q = 2.0  # percentile for the exclusion threshold


def inv_tp(x, y, ra0, dec0):
    x, y = np.radians(np.asarray(x) / 3600), np.radians(np.asarray(y) / 3600)
    a0, d0 = np.radians(ra0), np.radians(dec0)
    rho = np.hypot(x, y)
    c = np.arctan(rho)
    with np.errstate(invalid="ignore", divide="ignore"):
        dec = np.arcsin(np.cos(c) * np.sin(d0) + np.where(rho > 0, y * np.sin(c) * np.cos(d0) / rho, 0))
    ra = a0 + np.arctan2(x * np.sin(c), rho * np.cos(d0) * np.cos(c) - y * np.sin(d0) * np.sin(c))
    return np.degrees(ra), np.degrees(dec)


def psf(xs, ys, px, py):
    return np.exp(-((xs - px) ** 2 + (ys - py) ** 2) / (2 * SIG_PX ** 2)) / (2 * np.pi * SIG_PX ** 2)


class Tiles:
    def __init__(self, udir, nb_ra, nb_dec):
        self.t = []
        for name in TILES:
            img = fits.open(os.path.join(udir, f"{name}-img-m.fits"))[0]
            with gzip.open(os.path.join(udir, f"{name}-invvar-m.fits.gz")) as fh:
                iv = fits.open(fh)[0].data.astype(float)
            wcs = WCS(img.header)
            nx, ny = wcs.all_world2pix(nb_ra, nb_dec, 0)
            self.t.append((img.data.astype(float), iv, wcs, np.c_[nx, ny], cKDTree(np.c_[nx, ny])))

    def fit(self, k, px, py, ex=None):
        img, iv, _, nbp, nbt = self.t[k]
        x0, y0 = int(round(px)), int(round(py))
        ys, xs = np.mgrid[y0 - RAD:y0 + RAD + 1, x0 - RAD:x0 + RAD + 1]
        d, w = img[ys, xs].ravel(), iv[ys, xs].ravel()
        m = (np.hypot(xs - x0, ys - y0).ravel() <= RAD) & (w > 0) & np.isfinite(d)
        if m.sum() < 50:
            return np.nan
        cols = [psf(xs, ys, px, py).ravel(), np.ones(xs.size), (xs - x0).ravel(), (ys - y0).ravel()]
        for j in nbt.query_ball_point([px, py], NB_RAD):
            nx, ny = nbp[j]
            if np.hypot(nx - px, ny - py) < EXCL or (ex is not None and np.hypot(nx - ex[0], ny - ex[1]) < EXCL):
                continue
            cols.append(psf(xs, ys, nx, ny).ravel())
        A = np.array(cols).T[m]
        sw = np.sqrt(w[m])
        coef, *_ = np.linalg.lstsq(A * sw[:, None], d[m] * sw, rcond=None)
        return coef[0]

    def fit_radec(self, ra, dec, ex_ra=None, ex_dec=None):
        ra, dec = np.atleast_1d(ra), np.atleast_1d(dec)
        best = np.full(len(ra), -np.inf)
        res = np.full(len(ra), np.nan)
        for k, (img, _, wcs, _, _) in enumerate(self.t):
            px, py = wcs.all_world2pix(ra, dec, 0)
            exy = wcs.all_world2pix(ex_ra, ex_dec, 0) if ex_ra is not None else None
            edge = np.minimum.reduce([px, py, img.shape[1] - 1 - px, img.shape[0] - 1 - py])
            for j in np.where((edge > RAD + 1) & (edge > best))[0]:
                res[j] = self.fit(k, px[j], py[j], None if exy is None else (exy[0][j], exy[1][j]))
                best[j] = edge[j]
        return res


def local_noise(T, x, y, ep_xy0, rng, n=200):
    """local median and q02 around tangent-plane positions x, y (arcsec, Vega at epoch EP_UNWISE)"""
    med, q = np.full(len(x), np.nan), np.full(len(x), np.nan)
    for i in range(len(x)):
        rr = np.sqrt(rng.uniform(20 ** 2, 90 ** 2, n))
        th = rng.uniform(0, 2 * np.pi, n)
        ra, dec = inv_tp(x[i] + rr * np.sin(th), y[i] + rr * np.cos(th), *ep_xy0)
        f = T.fit_radec(ra, dec)
        f = f[np.isfinite(f)]
        if len(f) >= 100:
            med[i] = np.median(f)
            q[i] = np.percentile(f - med[i], Q)
    return med, q


def mag(f):
    return np.where(f > 0, 22.5 - 2.5 * np.log10(np.clip(f, 1e-12, None)), np.nan)


def main():
    udir, cw_csv, gdir, reach_csv, surv_csv, out = sys.argv[1:7]
    vra, vdec = vega_at(EPOCH)
    vra_u, vdec_u = vega_at(EP_UNWISE)
    cw = pd.read_csv(cw_csv)
    G = pd.read_parquet(os.path.join(gdir, "grp_f146.parquet"))
    G = G[(G.ndet >= 3) & (G.mag < 21)]
    gra, gdec = inv_tp(G.x.values, G.y.values, vra, vdec)
    cwx, cwy = tp(cw.ra.values, cw.dec.values, vra, vdec)
    dup = np.isfinite(cKDTree(np.c_[G.x.values, G.y.values]).query(np.c_[cwx, cwy], distance_upper_bound=2.0)[0])
    nb_ra = np.r_[gra, cw.ra.values[~dup]]
    nb_dec = np.r_[gdec, cw.dec.values[~dup]]
    T = Tiles(udir, nb_ra, nb_dec)
    L = [f"neighbours: {len(G)} Roman F146<21 groups + {int((~dup).sum())} CatWISE sources"]
    cw["x"], cw["y"] = tp(cw.ra.values, cw.dec.values, vra_u, vdec_u)
    cw["r"] = np.hypot(cw.x, cw.y) / 60

    cal = cw[(cw.r >= 15) & (cw.r < 25) & cw.w2mpro.between(13, 15) & (cw.cc_flags.astype(str).str.strip("0") == "")]
    ratio = T.fit_radec(cal.ra.values, cal.dec.values) / 10 ** (-0.4 * (cal.w2mpro.values - 22.5))
    scale = np.nanmedian(ratio)
    L.append(f"zero-point scale from {np.isfinite(ratio).sum()} CatWISE sources W2 13-15 at 15-25': "
             f"measured/catalogue flux = {scale:.3f} (16-84%: {np.nanpercentile(ratio, 16):.3f}-"
             f"{np.nanpercentile(ratio, 84):.3f})")

    rng = np.random.default_rng(1085)
    rows = []
    for a, b in RINGS:
        r = np.sqrt(rng.uniform(a * a, b * b, 600)) * 60
        th = rng.uniform(0, 2 * np.pi, 600)
        ra, dec = inv_tp(r * np.sin(th), r * np.cos(th), vra_u, vdec_u)
        f = T.fit_radec(ra, dec) / scale
        f = f[np.isfinite(f)]
        med = np.median(f)
        sig = 1.4826 * np.median(np.abs(f - med))
        q02 = np.percentile(f - med, Q)
        rows.append(dict(ring=f"{a}-{b}", n=len(f), median_nmgy=round(med, 1), sigma_nmgy=round(sig, 1),
                         q02_nmgy=round(q02, 1), q02_in_sigma=round(q02 / sig, 2),
                         W2_5sigma=round(22.5 - 2.5 * np.log10(5 * sig), 2),
                         W2_at_minus_q02=round(22.5 - 2.5 * np.log10(-q02), 2),
                         p_below_m3sig=round(np.mean(f - med < -3 * sig), 4),
                         p_below_m5sig=round(np.mean(f - med < -5 * sig), 4)))
    N = pd.DataFrame(rows)
    N.to_csv(os.path.join(out, "unwise_noise.csv"), index=False)
    L.append("(1) W2 forced-photometry noise at random positions (W2_at_minus_q02: a source of that W2 sits at the "
             "exclusion threshold if measured as zero):\n" + N.to_string(index=False))
    mids = [(a + b) / 2 for a, b in RINGS]
    sig_of = lambda rr: np.interp(rr, mids, N.sigma_nmgy.values)  # noqa: E731
    bias_of = lambda rr: np.interp(rr, mids, N.median_nmgy.values)  # noqa: E731

    drows = []
    for a, b in RINGS[:5]:
        r = np.sqrt(rng.uniform(a * a, b * b, 150)) * 60
        th = rng.uniform(0, 2 * np.pi, 150)
        med_l, q_l = local_noise(T, r * np.sin(th), r * np.cos(th), (vra_u, vdec_u), rng)
        q_l = q_l / scale
        thr = 22.5 - 2.5 * np.log10(np.clip(-q_l, 1e-6, None))
        drows.append(dict(ring=f"{a}-{b}", n=int(np.isfinite(thr).sum()), W2_thr_p10=round(np.nanpercentile(thr, 10), 2),
                          W2_thr_median=round(np.nanmedian(thr), 2), f_thr_gt_15p33=round(np.nanmean(thr > 15.33), 3),
                          f_thr_gt_16p09=round(np.nanmean(thr > 16.09), 3)))
    D = pd.DataFrame(drows)
    D.to_csv(os.path.join(out, "unwise_depthmap.csv"), index=False)
    L.append("(1b) local W2 exclusion threshold over random positions (fraction of area where a faint-tier companion "
             "could be excluded):\n" + D.to_string(index=False))

    pc = cw[cw.w2mpro.between(14.5, 15.5) & (cw.r >= 10) & (cw.r < 25)].copy()
    pc["f"] = T.fit_radec(pc.ra.values, pc.dec.values) / scale - bias_of(pc.r.values)
    pc = pc[np.isfinite(pc.f)].copy()
    pc["snr"] = pc.f / sig_of(pc.r.values)
    pc["dmag"] = mag(pc.f) - pc.w2mpro
    pc["zone"] = np.where(pc.r < 15, "10-15", "15-25")
    t = pc.groupby("zone").agg(n=("snr", "size"), f_gt3sigma=("snr", lambda s: (s > 3).mean()),
                               dmag_median=("dmag", "median"),
                               dmag_sigma=("dmag", lambda s: 1.4826 * np.nanmedian(np.abs(s - np.nanmedian(s)))))
    t.round(3).to_csv(os.path.join(out, "unwise_posctrl.csv"))
    L.append("(2) positive control, CatWISE W2 14.5-15.5:\n" + t.round(3).to_string())

    S = pd.read_csv(surv_csv)
    R = pd.read_csv(reach_csv)
    R = R[R.spt >= 28]
    ra, dec = inv_tp(S.x.values, S.y.values, vra, vdec)
    shift = np.array([PMRA, PMDEC]) * (EP_UNWISE - EPOCH) / 1000.0
    rac, decc = inv_tp(S.x.values + shift[0], S.y.values + shift[1], vra, vdec)
    xu, yu = tp(rac, decc, vra_u, vdec_u)
    med_l, q_l = local_noise(T, xu, yu, (vra_u, vdec_u), rng)
    b = med_l / scale
    S["W2_flux_stat"] = T.fit_radec(ra, dec) / scale - b
    S["W2_flux_comov"] = T.fit_radec(rac, decc, ra, dec) / scale - b
    S["sigma"] = sig_of(S.r_arcmin.values)
    S["q02"] = q_l / scale
    pred = []
    for m in S.mag.values:
        near = R[(R.F146_at_vega - m).abs() <= 0.75]
        pred.append((near.W2_at_vega.max() if len(near) else np.nan, len(near)))
    S["W2_pred_faintest"], S["n_pred"] = zip(*pred)
    S["flux_pred"] = 10 ** (-0.4 * (S.W2_pred_faintest - 22.5))
    S["W2_meas_comov"] = mag(S.W2_flux_comov)
    S["deficit_sigma"] = (S.flux_pred - S.W2_flux_comov) / S.sigma
    S["snr_stat"] = S.W2_flux_stat / S.sigma
    S["w2_verdict"] = np.select([S.W2_flux_comov.isna() | S.q02.isna(), S.W2_flux_comov - S.flux_pred < S.q02],
                                ["no fit", "excluded"], "consistent")
    cols = ["mag", "r_arcmin", "list", "W2_pred_faintest", "W2_flux_comov", "W2_meas_comov", "sigma", "q02",
            "deficit_sigma", "snr_stat", "w2_verdict"]
    name = os.path.splitext(os.path.basename(surv_csv))[0]
    S.to_csv(os.path.join(out, f"unwise_{name}.csv"), index=False)
    p = S[S.list != "secondary"]
    L.append(f"(3) {name}, bright+faint tiers ({len(p)}): " + repr(p.w2_verdict.value_counts().to_dict()) + "\n"
             + p[cols].round(2).sort_values("mag").to_string(index=False))
    s = S[S.list == "secondary"]
    L.append(f"    secondary tier ({len(s)}): " + repr(s.w2_verdict.value_counts().to_dict()))
    txt = "\n".join(L)
    open(os.path.join(out, f"unwise_{name}.txt"), "w", encoding="utf-8").write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
