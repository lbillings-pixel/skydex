"""Spitzer IRAC ch2 rung of the confirmation ladder (pre-registration amendment 4). See docs/04_prereg.md for the rule.

Usage: uv run --no-sync python tools/irac_check.py data/spitzer/mos outputs/phaseD/vetting/positions.csv data/groups data/gaia/gaia_dr3_vega_027.csv outputs/phaseD V01
"""
import os
import sys

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.spatial import cKDTree

sys.path.insert(0, __file__.rsplit("tools", 1)[0] + "tools")
from footprints import EPOCH, vega_at  # noqa: E402
from irac_geom import comoving, epoch, mosaics  # noqa: E402
from unwise_forced import inv_tp  # noqa: E402

R_AP, R_IN, R_OUT = 2.4, 6.0, 12.0
APCOR = 1.23
ZP = 179.7
FWHM = 1.95
MINCOV = 10
NOFF = 300
DW = 0.2


class Mosaic:
    def __init__(self, d):
        self.h = fits.getheader(d["maic"])
        self.img = fits.getdata(d["maic"]).astype(float)
        self.cov = fits.getdata(d["mcov"]).astype(float)
        self.w = WCS(self.h)
        self.t = epoch(self.h)
        self.scale = abs(self.w.proj_plane_pixel_scales()[0].to_value("arcsec"))
        self.pix_sr = (self.scale / 206264.806) ** 2
        n = int(np.ceil(R_OUT / self.scale)) + 2
        yy, xx = np.mgrid[-n:n + 1, -n:n + 1]
        self.n, self.yy, self.xx = n, yy, xx

    def pix(self, ra, dec):
        x, y = self.w.all_world2pix(np.atleast_1d(ra), np.atleast_1d(dec), 0)
        return x, y

    def coverage(self, ra, dec):
        x, y = self.pix(ra, dec)
        xi, yi = np.round(x).astype(int), np.round(y).astype(int)
        ok = (xi >= 0) & (yi >= 0) & (xi < self.cov.shape[1]) & (yi < self.cov.shape[0])
        out = np.zeros(len(xi))
        out[ok] = self.cov[yi[ok], xi[ok]]
        return out

    def phot(self, ra, dec, inject=None):
        """aperture flux (Jy, aperture-corrected) at each position; inject = (flux_tot_Jy) Gaussian added at it"""
        x, y = self.pix(ra, dec)
        out = np.full(len(x), np.nan)
        for i, (px, py) in enumerate(zip(x, y)):
            xi, yi = int(round(px)), int(round(py))
            if not (self.n <= xi < self.img.shape[1] - self.n and self.n <= yi < self.img.shape[0] - self.n):
                continue
            st = self.img[yi - self.n:yi + self.n + 1, xi - self.n:xi + self.n + 1].copy()
            dx, dy = self.xx + xi - px, self.yy + yi - py
            r = np.hypot(dx, dy) * self.scale
            if inject is not None:
                s = FWHM / 2.3548 / self.scale
                g = np.exp(-(dx ** 2 + dy ** 2) / (2 * s * s)) / (2 * np.pi * s * s)
                st = st + inject / (self.pix_sr * 1e6) * g
            ap, an = r <= R_AP, (r >= R_IN) & (r <= R_OUT)
            if np.isfinite(st[ap]).sum() < 0.8 * ap.sum() or np.isfinite(st[an]).sum() < 20:
                continue
            bkg = np.nanmedian(st[an])
            out[i] = np.nansum(st[ap] - bkg) * self.pix_sr * 1e6 * APCOR
        return out


def gauss_ap_fraction():
    s = FWHM / 2.3548
    return 1 - np.exp(-R_AP ** 2 / (2 * s * s))


def combine(fl, sig):
    w = 1 / sig ** 2
    ok = np.isfinite(fl)
    return np.nansum(np.where(ok, fl * w, 0), axis=0) / np.nansum(np.where(ok, w, 0), axis=0)


def mag(f):
    return np.where(f > 0, -2.5 * np.log10(np.clip(f, 1e-30, None) / ZP), np.nan)


def main():
    mdir, pos, gdir, gaia, out = sys.argv[1:6]
    vids = sys.argv[6:]
    M = [Mosaic(d) for _, d in sorted(mosaics(mdir).items())]
    P = pd.read_csv(pos).set_index("vid")
    U = pd.read_csv(os.path.join(out, "unwise_survivors_primary.csv")).set_index("g")
    W2_PRED = {v: U.loc[P.loc[v, "g"], "W2_pred_faintest"] for v in vids}
    vra, vdec = vega_at(EPOCH)
    G = pd.read_parquet(os.path.join(gdir, "grp_f146.parquet"))
    G = G[(G.ndet >= 3) & (G.mag < 21)]
    sra, sdec = inv_tp(G.x.values, G.y.values, vra, vdec)
    rng = np.random.default_rng(4)
    L = []
    for v in vids:
        ra0, dec0 = P.loc[v, "ra"], P.loc[v, "dec"]
        use = [m for m in M if m.coverage(*comoving(ra0, dec0, m.t))[0] >= MINCOV]
        # offsets avoiding Roman F146 < 21 sources near the offset positions (at the Roman epoch)
        offs = []
        tree = cKDTree(np.c_[(sra - ra0) * np.cos(np.radians(dec0)) * 3600, (sdec - dec0) * 3600])
        while len(offs) < NOFF:
            r, th = np.sqrt(rng.uniform(15 ** 2, 60 ** 2)), rng.uniform(0, 2 * np.pi)
            o = (r * np.sin(th), r * np.cos(th))
            if not tree.query_ball_point(o, 3.0):
                offs.append(o)
        offs = np.array(offs)
        rows = []
        F_c, F_s, B_c, B_s, sig = [], [], [], [], []
        f_pred = ZP * 10 ** (-0.4 * (W2_PRED[v] + DW))
        f_tot = f_pred / (APCOR * gauss_ap_fraction())
        INJ = []
        for m in use:
            rc, dc = comoving(ra0, dec0, m.t)
            sep = np.hypot((rc - ra0) * np.cos(np.radians(dec0)), dc - dec0) * 3600
            oc_ra = rc + offs[:, 0] / 3600 / np.cos(np.radians(dc))
            oc_de = dc + offs[:, 1] / 3600
            os_ra = ra0 + offs[:, 0] / 3600 / np.cos(np.radians(dec0))
            os_de = dec0 + offs[:, 1] / 3600
            bc = m.phot(oc_ra, oc_de)
            bs = m.phot(os_ra, os_de)
            s = 1.4826 * np.nanmedian(np.abs(bc - np.nanmedian(bc)))
            fc, fs = m.phot([rc], [dc])[0], m.phot([ra0], [dec0])[0]
            inj = m.phot(oc_ra[:60], oc_de[:60], inject=f_tot) - bc[:60]  # injected flux recovered at offsets
            INJ.append(m.phot([rc], [dc], inject=f_tot)[0])
            F_c.append(fc), F_s.append(fs), B_c.append(bc), B_s.append(bs), sig.append(s)
            rows.append(dict(vid=v, aor=m.h.get("AORKEY"), epoch=round(m.t, 3), cov=int(m.coverage(rc, dc)[0]),
                             sep_comov_stat=round(sep, 2), sigma_uJy=round(s * 1e6, 2),
                             flux_comov_uJy=round(fc * 1e6, 2), snr_comov=round((fc - np.nanmedian(bc)) / s, 2),
                             flux_stat_uJy=round(fs * 1e6, 2), snr_stat=round((fs - np.nanmedian(bs)) / s, 2),
                             inj_recovery=round(np.nanmedian(inj) / f_pred, 3)))
        E = pd.DataFrame(rows)
        sig = np.array(sig)[:, None]
        Bc, Bs = combine(np.array(B_c), sig), combine(np.array(B_s), sig)
        Fc = combine(np.array(F_c)[:, None], sig)[0]
        Fs = combine(np.array(F_s)[:, None], sig)[0]
        Fi = combine(np.array(INJ)[:, None], sig)[0]
        mc, ms = np.nanmedian(Bc), np.nanmedian(Bs)
        sc = 1.4826 * np.nanmedian(np.abs(Bc - mc))
        ss = 1.4826 * np.nanmedian(np.abs(Bs - ms))
        q02 = np.nanpercentile(Bc - mc, 2)
        excluded = (Fc - mc) - f_pred < q02
        inj_excluded = (Fi - mc) - f_pred < q02
        far = E.sep_comov_stat > 2
        verdict = ("excluded" if excluded else
                   "comoving" if (Fc - mc) / sc > 5 and (Fs - ms) / ss < 3 else
                   "background" if (Fs - ms) / ss > 5 else "unconfirmed")
        E.to_csv(os.path.join(out, f"irac_{v}_epochs.csv"), index=False)
        L.append(f"== {v}: {len(use)} mosaics with >= {MINCOV} frames at the comoving position\n" + E.to_string(index=False))
        L.append(f"   combined: comoving flux {(Fc - mc) * 1e6:.2f} uJy (S/N {(Fc - mc) / sc:.2f}); stationary "
                 f"{(Fs - ms) * 1e6:.2f} uJy (S/N {(Fs - ms) / ss:.2f}); blank sigma {sc * 1e6:.2f} uJy "
                 f"(5 sigma [4.5] = {mag(5 * sc)[()]:.2f}); q02 {q02 * 1e6:.2f} uJy")
        L.append(f"   predicted cold companion [4.5] = {W2_PRED[v] + DW:.2f} -> {f_pred * 1e6:.2f} uJy "
                 f"({f_pred / sc:.1f} sigma); measured - predicted = {(Fc - mc - f_pred) * 1e6:.2f} uJy")
        L.append(f"   injection at the comoving positions: recovered {(Fi - mc) * 1e6:.2f} uJy "
                 f"({(Fi - mc) / f_pred:.2f} of injected), excluded? {bool(inj_excluded)}; epochs with comoving-"
                 f"stationary separation > 2\": {int(far.sum())}")
        L.append(f"   VERDICT {v}: {verdict}")

    # motion positive control
    ga = pd.read_csv(gaia)
    ga["pm"] = np.hypot(ga.pmra, ga.pmdec)
    cand = ga[ga.pm > 30].sort_values("pm", ascending=False)
    done = 0
    for _, s in cand.iterrows():
        uses = []
        for m in M:
            dt = m.t - s.ref_epoch
            r_t = s.ra + s.pmra * dt / 3.6e6 / np.cos(np.radians(s.dec))
            d_t = s.dec + s.pmdec * dt / 3.6e6
            if m.coverage(r_t, d_t)[0] >= MINCOV:
                uses.append((m, r_t, d_t))
        if len(uses) < 2:
            continue
        dt = EPOCH - s.ref_epoch
        r_f = s.ra + s.pmra * dt / 3.6e6 / np.cos(np.radians(s.dec))
        d_f = s.dec + s.pmdec * dt / 3.6e6
        fm = np.array([m.phot([a], [b])[0] for m, a, b in uses])
        ff = np.array([m.phot([r_f], [d_f])[0] for m, _, _ in uses])
        L.append(f"motion control: Gaia G={s.phot_g_mean_mag:.1f} PM={s.pm:.0f} mas/yr in {len(uses)} mosaics "
                 f"(epochs {min(m.t for m, _, _ in uses):.1f}-{max(m.t for m, _, _ in uses):.1f}): median flux at PM-propagated "
                 f"positions {np.nanmedian(fm) * 1e6:.1f} uJy vs fixed 2026.93 position {np.nanmedian(ff) * 1e6:.1f} uJy; "
                 f"shift {s.pm * (EPOCH - min(m.t for m, _, _ in uses)) / 1000:.1f}\"")
        done += 1
        if done >= 3:
            break
    txt = "\n".join(L)
    open(os.path.join(out, "irac_check.txt"), "w", encoding="utf-8").write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
