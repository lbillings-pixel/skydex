"""Stage 2 forced photometry on the per-visit stamps from tools/pf_stamps.py.

Per stamp: aperture sum within R_AP = 0.2" (the catalogue's aper02 radius) at the stamp centre (the source's median
catalogue pixel position), local background = median of the 0.6-0.9" annulus, noise = robust std of 0.2" aperture sums at
up to 200 random source-free positions in the same stamp (so correlated noise is included). Conversion to the catalogue's
PSF-flux scale: median of psf_flux / aper02_flux over compact (r50 0.10-0.15"), unflagged, S/N > 30 detections of the same
skycell, visit and filter (pf/cat), times the MJy/sr -> nJy pixel factor; this is checked on control stars.

Per source and band: per-visit flux, error, S/N; inverse-variance mean; chi2 of the visits (p value).
Writes <out_prefix>_visits.csv and <out_prefix>_bands.csv.

Usage: python -I pf_forced.py <stamp_dir> pf/cat <out_prefix> [<cell>_<sid> ...]   (default: every npz in stamp_dir)
"""
import glob, os, sys
import numpy as np, pandas as pd
from scipy.stats import chi2 as chi2d

sdir, cdir, pre = sys.argv[1:4]
names = sys.argv[4:] or sorted(os.path.basename(p)[:-4] for p in glob.glob(os.path.join(sdir, "*.npz")))
PIX = 0.055
R_AP = 0.2 / PIX
PIXNJY = (PIX / 206264.806) ** 2 * 1e15  # MJy/sr per pixel -> nJy
rng = np.random.default_rng(7)
yy, xx = np.mgrid[-50:51, -50:51]
rr = np.hypot(xx, yy)
ap = rr <= R_AP
ann = (rr >= 0.6 / PIX) & (rr <= 0.9 / PIX)
apc_cache = {}


def apcorr(cell, visit, filt):
    k = (cell, visit, filt)
    if k not in apc_cache:
        d = pd.read_parquet(os.path.join(cdir, cell + ".parquet"), columns=["visit", "filter", "psf_flux", "psf_flux_err",
                                                                             "aper02_flux", "fluxfrac_radius_50", "psf_flags", "warning_flags"])
        for (v, f), g in d.groupby(["visit", "filter"]):
            g = g[(g.psf_flags == 0) & (g.warning_flags == 0) & g.fluxfrac_radius_50.between(0.10, 0.15)
                  & (g.psf_flux / g.psf_flux_err > 30) & (g.aper02_flux > 0)]
            apc_cache[(cell, str(v), f)] = (float(np.median(g.psf_flux / g.aper02_flux)) if len(g) >= 5 else np.nan, len(g))
    return apc_cache.get((cell, str(visit), filt), (np.nan, 0))


def phot(img):
    core = img[rr <= R_AP + 1]  # pixels the aperture uses (2026-12-11: was the full 13x13 core, too strict)
    if (~np.isfinite(core)).any() or (core == 0).mean() > 0.05:  # no coverage at the source in this visit
        return np.nan, np.nan, 0
    img = np.nan_to_num(img, nan=0.0)
    bkg = np.median(img[ann])
    s = img - bkg
    flux = s[ap].sum()
    # noise: random apertures away from the centre and from bright pixels
    mad = 1.4826 * np.median(np.abs(s - np.median(s)))
    bright = s > 3 * mad
    from scipy.ndimage import binary_dilation
    bad = binary_dilation(bright, iterations=4) | (rr < 1.0 / PIX)
    sums = []
    r0 = int(np.ceil(R_AP)) + 1
    for _ in range(2000):
        cx, cy = rng.integers(r0, 101 - r0, 2)
        sl = (slice(cy - r0, cy + r0 + 1), slice(cx - r0, cx + r0 + 1))
        m = (np.hypot(*np.mgrid[-r0:r0 + 1, -r0:r0 + 1]) <= R_AP)
        if bad[sl][m].any():
            continue
        sums.append(s[sl][m].sum())
        if len(sums) >= 200:
            break
    sums = np.array(sums)
    err = 1.4826 * np.median(np.abs(sums - np.median(sums))) if len(sums) >= 30 else np.nan
    return flux, err, len(sums)


import json
MODEL = json.load(open(os.environ.get("PF_CALIB", "pf/calib.json")))["model"]
MDIR = os.environ.get("PF_MERGED", "pf/merged")
rows = []
for nm in names:
    cell, sid = nm.rsplit("_", 1)
    z = np.load(os.path.join(sdir, nm + ".npz"))
    meta = pd.read_csv(os.path.join(sdir, nm + "_meta.csv"), dtype={"visit": str})
    zp = pd.read_csv(os.path.join(MDIR, cell + "_zp.csv"), dtype={"visit": str})
    zoff = {(r.filter, r.visit): r.off for r in zp.itertuples()}
    for m in meta.itertuples():
        k = f"{m.filter}_{m.visit}"
        if k not in z:
            continue
        f, e, nr = phot(z[k])
        c, nc = apcorr(cell, m.visit, m.filter)
        if not np.isfinite(c):  # too few stars in this visit: median over the cell's visits in this band
            cs = [v[0] for kk, v in apc_cache.items() if kk[0] == cell and kk[2] == m.filter and v[1] >= 5]
            c, nc = (float(np.median(cs)), -len(cs)) if cs else (np.nan, 0)
        off = zoff.get((m.filter, m.visit), 0.0)
        g = PIXNJY * c * 10 ** (0.4 * off)
        fl = f * g
        er = np.sqrt((e * g) ** 2 + (MODEL[m.filter]["floor"] * max(fl, 0)) ** 2)
        rows.append(dict(name=nm, cell=cell, sid=int(sid), filter=m.filter, visit=m.visit, date=str(m.time_mean)[:10],
                         exptime=m.exptime, flux=fl, err=er, n_rand=nr, apcorr=c, n_apcorr=nc, zp_off=off))
V = pd.DataFrame(rows)
V["snr"] = V.flux / V.err
V.to_csv(pre + "_visits.csv", index=False)
out = []
for (nm, b), g in V.dropna(subset=["flux", "err"]).groupby(["name", "filter"]):
    w = 1 / g.err ** 2
    mu = (g.flux * w).sum() / w.sum()
    e = 1 / np.sqrt(w.sum())
    c2 = ((g.flux - mu) ** 2 * w).sum()
    out.append(dict(name=nm, filter=b, nvis=len(g), flux=mu, err=e, snr=mu / e, chi2=c2,
                    p_const=chi2d.sf(c2, len(g) - 1) if len(g) > 1 else 1.0,
                    mag=31.4 - 2.5 * np.log10(mu) if mu > 0 else np.nan,
                    mag_2sig_limit=31.4 - 2.5 * np.log10(max(mu, 0) + 2 * e)))
Bd = pd.DataFrame(out)
Bd.to_csv(pre + "_bands.csv", index=False)
print(Bd.round(3).to_string(index=False))
