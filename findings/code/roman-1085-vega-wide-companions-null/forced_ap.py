"""Amendment 5 E4: forced aperture photometry in F146, F087 and F062 at the vetted objects.

For every covering exposure x detector: a strip of SCI and DQ around the object is range-read from the L2 _cal.asdf.
- Object pixel: from the _wcs.asdf gwcs.
- Aperture: radius 3 px, with sky the median of an 8-15 px annulus. Pixels flagged DO_NOT_USE make the measurement
  invalid.
- Noise: the robust standard deviation of 150 blank apertures in the strip, each more than 1" (9 px) from any
  catalogue source.
- Calibration: unsaturated point sources from the same exposure's catalogue in the strip (psf_flags 0, S/N 20-300,
  no neighbour within 1", is_extended false), measured in the same aperture. ZP = median(m_psf + 2.5 log10(ap)), so
  flux in nJy = ap x 10^(-0.4 (ZP - 31.4)).
- Combination: inverse-variance mean flux per filter, and the AB colour with respect to F146.
Also lists F146 and F087 groups within 1.5", and the catalogue aper04 colour for comparison.

Usage: uv run --no-sync python tools/forced_ap.py outputs/phaseD data/groups data/cats <keys_1085_L2.tsv.gz> data/cutcache V02 V03 V05
"""
import gzip
import zlib
import os
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
from matplotlib.path import Path
from scipy.spatial import cKDTree

sys.path.insert(0, __file__.rsplit("tools", 1)[0] + "tools")
from cutouts import NX, block_offsets, read_rows, wcs_for  # noqa: E402
from footprints import EPOCH, tangent, vega_at  # noqa: E402

R_AP, R_IN, R_OUT = 3.0, 8.0, 15.0
HY, HX = 200, 400


def apflux(sci, bad, x, y):
    yy, xx = np.mgrid[0:sci.shape[0], 0:sci.shape[1]]
    r = np.hypot(xx - x, yy - y)
    ap = r <= R_AP
    ann = (r >= R_IN) & (r <= R_OUT) & ~bad & np.isfinite(sci)
    if ap.sum() == 0 or bad[ap].any() or not np.isfinite(sci[ap]).all() or ann.sum() < 30:
        return np.nan
    return float(np.sum(sci[ap] - np.median(sci[ann])))


def measure(job, ra, dec, sizes, cache, cats, rng):
    visit, exp, det, filt, name = job
    base = f"roman/public/1085/L2/{visit}_{exp:04d}_{det}_{filt}"
    w = wcs_for(base + "_wcs.asdf", cache)
    x, y = (float(v) for v in w.invert(ra, dec))
    y0, y1 = max(0, int(y) - HY), min(NX, int(y) + HY + 1)
    x0, x1 = max(0, int(x) - HX), min(NX, int(x) + HX + 1)
    key = base + "_cal.asdf"
    offs = block_offsets(key, sizes[key])
    sci = read_rows(key, offs[9], 4, "<f4", y0, y1)[:, x0:x1].astype(float)
    bad = (read_rows(key, offs[10], 4, "<u4", y0, y1)[:, x0:x1] & 1) > 0
    c = pd.read_parquet(os.path.join(cats, name),
                        columns=["x_psf", "y_psf", "psf_flux", "psf_flux_err", "psf_flags", "is_extended"])
    c = c[np.isfinite(c.x_psf)]
    cx, cy = c.x_psf.values - x0, c.y_psf.values - y0
    inside = (cx > R_OUT) & (cx < sci.shape[1] - R_OUT) & (cy > R_OUT) & (cy < sci.shape[0] - R_OUT)
    T = cKDTree(np.c_[c.x_psf.values, c.y_psf.values])
    nn = T.query(np.c_[c.x_psf.values, c.y_psf.values], k=2)[0][:, 1]
    snr = c.psf_flux / c.psf_flux_err
    cal = inside & (c.psf_flags == 0).values & (snr.values > 20) & (snr.values < 300) & (nn > 9) & ~c.is_extended.values.astype(bool)
    zps = []
    for k in np.where(cal)[0]:
        f = apflux(sci, bad, cx[k], cy[k])
        if f > 0:
            zps.append(31.4 - 2.5 * np.log10(c.psf_flux.values[k]) + 2.5 * np.log10(f))
    xo, yo = x - x0, y - y0
    f_obj = apflux(sci, bad, xo, yo)
    blanks = []
    tries = 0
    while len(blanks) < 150 and tries < 3000:
        tries += 1
        bx, by = rng.uniform(R_OUT, sci.shape[1] - R_OUT), rng.uniform(R_OUT, sci.shape[0] - R_OUT)
        if len(T.query_ball_point([bx + x0, by + y0], 9.0)) or np.hypot(bx - xo, by - yo) < 20:
            continue
        f = apflux(sci, bad, bx, by)
        if np.isfinite(f):
            blanks.append(f)
    if len(zps) < 3 or len(blanks) < 50:
        return None
    zp = float(np.median(zps))
    s = 1.4826 * np.median(np.abs(np.array(blanks) - np.median(blanks)))
    k = 10 ** (-0.4 * (zp - 31.4))
    return dict(visit=visit, exp=exp, det=det, filt=filt, x=round(x, 1), y=round(y, 1), n_cal=len(zps),
                zp_scatter=round(float(np.std(zps)), 3), flux_nJy=f_obj * k, sigma_nJy=s * k)


def main():
    out, gdir, cats, keys_tsv, cache = sys.argv[1:6]
    vids = sys.argv[6:]
    sizes = {l.split("\t")[0]: int(l.split("\t")[1]) for l in gzip.open(keys_tsv, "rt")}
    P = pd.read_csv(os.path.join(out, "vetting", "positions.csv")).set_index("vid")
    vra, vdec = vega_at(EPOCH)
    rng = np.random.default_rng(5)
    rows, L = [], []
    for v in vids:
        o = P.loc[v]
        for flt in ("f146", "f087", "f062"):
            foot = pd.read_csv(os.path.join(gdir, f"foot_{flt}.csv"))
            jobs = []
            for _, r in foot.iterrows():
                q = [float(s) for s in r.s_region.split()]
                poly = np.array([tangent(q[i], q[i + 1], vra, vdec) for i in range(0, len(q), 2)]) * 3600
                if Path(poly).contains_point((o.x, o.y)):
                    jobs.append((r.visit, int(r.exp), r.det, flt, r["name"]))
            with ThreadPoolExecutor(6) as ex:
                res = list(ex.map(lambda j: measure(j, o.ra, o.dec, sizes, cache, cats,
                                                    np.random.default_rng(zlib.crc32(str(j[:4]).encode()))), jobs))
            for r in res:
                if r is not None and np.isfinite(r["flux_nJy"]):
                    rows.append(dict(vid=v, **r))
        # neighbours
        for flt in ("f146", "f087"):
            G = pd.read_parquet(os.path.join(gdir, f"grp_{flt}.parquet"))
            d = np.hypot(G.x - o.x, G.y - o.y)
            nb = G[d < 1.5].assign(sep=d[d < 1.5]).sort_values("sep")
            L.append(f"{v} {flt} groups within 1.5\": " + "; ".join(
                f"sep {r.sep:.2f}\" mag {r.mag:.2f} ndet {int(r.ndet)}" for _, r in nb.iterrows()))
    D = pd.DataFrame(rows)
    D.to_csv(os.path.join(out, "forced_ap.csv"), index=False)
    for v in vids:
        res = {}
        for flt in ("f146", "f087", "f062"):
            d = D[(D.vid == v) & (D.filt == flt)]
            if len(d) == 0:
                res[flt] = (np.nan, np.nan, 0)
                continue
            w = 1 / d.sigma_nJy ** 2
            f = float((d.flux_nJy * w).sum() / w.sum())
            e = float(1 / np.sqrt(w.sum()))
            chi = float(np.sqrt(np.mean(((d.flux_nJy - f) / d.sigma_nJy) ** 2)))
            res[flt] = (f, e, len(d))
            mag = 31.4 - 2.5 * np.log10(f) if f > 0 else np.nan
            L.append(f"{v} {flt}: n={len(d)} flux {f:.1f} +/- {e:.1f} nJy (S/N {f / e:.1f}; AB {mag:.2f}); "
                     f"rms of normalised residuals {chi:.2f}; median ZP scatter {d.zp_scatter.median():.3f}")
        f146 = res["f146"][0]
        for flt in ("f087", "f062"):
            f, e, n = res[flt]
            if n == 0:
                continue
            lo = f + 2 * e
            col = -2.5 * np.log10(f / f146) if f > 0 else np.nan
            col2 = -2.5 * np.log10(lo / f146) if lo > 0 else np.nan
            L.append(f"   {v} {flt} - F146 = {col:.2f} (2-sigma lower limit on colour, from flux + 2 sigma: {col2:.2f})")
    txt = "\n".join(L)
    open(os.path.join(out, "forced_ap.txt"), "w", encoding="utf-8").write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
