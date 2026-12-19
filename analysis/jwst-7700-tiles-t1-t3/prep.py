"""Steps 1-2 of the pre-registration for one detector: destripe, align, resample to one grid, PSF, template subtraction.

usage: prep.py <cal_dir> <out_dir> <det> [inject.json [tag]]
Writes <out_dir>/<det>[_inj].npz-style .npy files: diff (48,H,W) float32 with NaN where masked, var (48,), meta json.
With inject.json, moving PSFs are added to the calibrated exposures BEFORE step 1 (PSF taken from a run without injection).
"""
import glob
import json
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage as ndi

warnings.filterwarnings("ignore")
PAD = 24          # pixels added round the reference frame so that dithers stay inside
DX = 150          # further columns on the +x side: the 16 dithers reach 145 pixels that way (run 1 lost them)
OS = 4            # PSF oversampling
HALF = 10         # PSF half width, pixels
NWORK = 5


def load(f):
    with fits.open(f, memmap=False) as h:
        hdr, p = h["SCI"].header, h[0].header
        sci, dq = h["SCI"].data.astype("f4"), h["DQ"].data
        mjd = float(hdr.get("EXPMID") or p.get("EXPMID"))
        zp = -2.5 * np.log10(float(hdr["PIXAR_SR"]) * 1e6) + 8.90     # AB mag of 1 MJy/sr summed over one pixel
    sci[(dq & 1) > 0] = np.nan
    return sci, hdr, mjd, zp


def destripe(a):
    """Sky per amplifier (4 x 512 columns), then the row median per amplifier, sources masked."""
    out = a.copy()
    sm = ndi.uniform_filter(np.nan_to_num(a, nan=np.nanmedian(a)), 5)
    m = np.median(sm)
    src = ndi.binary_dilation(sm > m + 4 * 1.4826 * np.median(np.abs(sm - m)), iterations=4)
    w = np.where(src, np.nan, a)
    for k in range(4):
        s = slice(512 * k, 512 * (k + 1))
        sky = np.nanmedian(w[:, s])
        row = np.nanmedian(w[:, s], axis=1) - sky
        n = np.isfinite(w[:, s]).sum(1)
        row[(n < 100) | ~np.isfinite(row)] = 0
        out[:, s] -= sky + row[:, None]
    return out


def psf_eval(epsf, dx, dy):
    """Pixel-integrated PSF value at offsets (pixels) from the source centre."""
    c = HALF * OS
    return ndi.map_coordinates(epsf, [np.asarray(dy) * OS + c, np.asarray(dx) * OS + c], order=1, cval=0.0)


def one(args):
    f, ref_hdr, shift, inj, epsf_file = args
    sci, hdr, mjd, zp = load(f)
    w, wr = WCS(hdr, naxis=2), WCS(ref_hdr, naxis=2)
    if inj:
        epsf = np.load(epsf_file)
        for o in inj:
            k = int(np.argmin(np.abs(np.array(o["mjd"]) - mjd)))
            assert abs(o["mjd"][k] - mjd) < 2e-4               # the two modules' mid-times differ by up to 11 s (0.001 arcsec)
            lx, ly = w.wcs_world2pix(o["ra"][k], o["dec"][k], 0)
            if not (-80 < lx < 2127 and -80 < ly < 2127):       # far from this detector: the distortion solution does not converge there
                continue
            # each exposure lasts 902 s: smear over five sub-times along the local motion
            for t in (-2, -1, 0, 1, 2):
                dt = t * 180.0 / 3600.0
                ra, dec = o["ra"][k] + o["vra"][k] * dt / 3600 / np.cos(np.radians(o["dec"][k])), o["dec"][k] + o["vdec"][k] * dt / 3600
                x, y = w.all_world2pix(ra, dec, 0)
                if not (-HALF < x < 2047 + HALF and -HALF < y < 2047 + HALF):
                    continue
                x0, y0 = int(round(float(x))), int(round(float(y)))
                yy, xx = np.mgrid[max(0, y0 - HALF + 1):min(2048, y0 + HALF), max(0, x0 - HALF + 1):min(2048, x0 + HALF)]
                if yy.size:
                    sci[yy, xx] += 0.2 * 10 ** (-0.4 * (o["mag"] - zp)) * psf_eval(epsf, xx - x, yy - y)
    d = destripe(sci)
    # map every pixel of the reference grid to this exposure (WCS evaluated on a coarse grid, then interpolated)
    ny, nx = 2048 + 2 * PAD, 2048 + 2 * PAD + DX
    gx, gy = np.meshgrid(np.linspace(0, nx - 1, 65) - PAD, np.linspace(0, ny - 1, 65) - PAD)
    ra, dec = wr.all_pix2world(gx.ravel(), gy.ravel(), 0)
    px, py = w.all_world2pix(ra, dec, 0, tolerance=1e-5)
    yy, xx = np.mgrid[0:ny, 0:nx].astype("f4"); yy *= 64 / (ny - 1); xx *= 64 / (nx - 1)
    mx = ndi.map_coordinates((px - gx.ravel()).reshape(65, 65), [yy, xx], order=1).astype("f4")
    my = ndi.map_coordinates((py - gy.ravel()).reshape(65, 65), [yy, xx], order=1).astype("f4")
    yy, xx = np.mgrid[0:ny, 0:nx].astype("f4") - PAD
    cx, cy = xx + mx + shift[0], yy + my + shift[1]
    bad = ~np.isfinite(d)
    filled = np.where(bad, 0, d)
    out = ndi.map_coordinates(filled, [cy, cx], order=3, cval=0.0, prefilter=True).astype("f4")
    b = ndi.map_coordinates(bad.astype("f4"), [cy, cx], order=1, cval=1.0)
    out[(b > 0.05) | (cx < 0) | (cy < 0) | (cx > 2047) | (cy > 2047)] = np.nan
    return out, mjd, zp


def run_all(files, ref_hdr, shifts, inj=None, epsf_file=None):
    with ProcessPoolExecutor(NWORK) as ex:
        return list(ex.map(one, [(f, ref_hdr, s, inj, epsf_file) for f, s in zip(files, shifts)]))


def find_sources(img, sig, thr):
    sm = ndi.gaussian_filter(np.nan_to_num(img), 0.8)
    pk = (sm == ndi.maximum_filter(sm, 9)) & (sm > thr * sig) & np.isfinite(img)
    y, x = np.nonzero(pk)
    return x, y, sm[y, x]


def centroid(img, x, y, r=2):
    c = img[y - r:y + r + 1, x - r:x + r + 1]
    if c.shape != (2 * r + 1, 2 * r + 1) or not np.isfinite(c).all():
        return None
    c = c - np.min(c)
    g = np.arange(-r, r + 1)
    return x + (c.sum(0) * g).sum() / c.sum(), y + (c.sum(1) * g).sum() / c.sum()


def measure_shifts(stack, frames, sig):
    x, y, s = find_sources(stack, sig, 25)
    o = np.argsort(-s)[:400]
    out = []
    for fr in frames:
        dx, dy = [], []
        for i in o:
            a, b = centroid(stack, x[i], y[i]), centroid(fr, x[i], y[i])
            if a and b:
                dx.append(b[0] - a[0]); dy.append(b[1] - a[1])
        dx, dy = np.array(dx), np.array(dy)
        out.append((float(np.median(dx)), float(np.median(dy)), len(dx), float(1.4826 * np.median(np.abs(dx - np.median(dx))))))
    return out


def build_psf(frames, stack, sig):
    """Empirical PSF, OS-times oversampled, from the most compact isolated sources of the stack."""
    x, y, s = find_sources(stack, sig, 60)
    keep = []
    n = stack.shape[0]
    for i in range(len(x)):
        if not (30 < x[i] < n - 30 and 30 < y[i] < n - 30):
            continue
        c = stack[y[i] - 12:y[i] + 13, x[i] - 12:x[i] + 13]
        if not np.isfinite(c).all():
            continue
        yy, xx = np.mgrid[-12:13, -12:13]
        r = np.hypot(xx, yy)
        f1, f2 = c[r < 1.6].sum(), c[r < 5].sum()
        near = (np.hypot(x - x[i], y - y[i]) < 14).sum() - 1
        keep.append((f1 / f2, i, near, f2))
    conc = np.array([k[0] for k in keep]); nearn = np.array([k[2] for k in keep])
    hi = np.sort(conc[nearn == 0])[-8:].mean()          # the compact limit is the stellar locus
    sel = [k for k in keep if k[2] == 0 and k[0] > 0.93 * hi]
    G = np.arange(-HALF, HALF + 1 / OS / 2, 1 / OS)
    num, den = np.zeros((len(G), len(G))), np.zeros((len(G), len(G)))
    for fr in frames:
        for _, i, _, f2 in sel:
            c = centroid(stack, x[i], y[i], 2)
            if c is None:
                continue
            yy, xx = np.mgrid[y[i] - HALF:y[i] + HALF + 1, x[i] - HALF:x[i] + HALF + 1]
            v = fr[yy, xx]
            # subpixel sampling comes from the spread of source centres over pixel phase
            ix = np.rint((xx - c[0] + HALF) * OS).astype(int); iy = np.rint((yy - c[1] + HALF) * OS).astype(int)
            ok = np.isfinite(v) & (ix >= 0) & (iy >= 0) & (ix < len(G)) & (iy < len(G))
            np.add.at(num, (iy[ok], ix[ok]), v[ok] * f2 / f2 ** 2 * f2)
            np.add.at(den, (iy[ok], ix[ok]), f2)
    s1 = 0.6
    e = ndi.gaussian_filter(num, s1) / np.maximum(ndi.gaussian_filter(den, s1), 1e-9)
    yy, xx = np.meshgrid(G, G, indexing="ij")
    r = np.hypot(xx, yy)
    e -= np.median(e[(r > 8.5) & (r < HALF)])
    e *= np.clip((HALF - r) / 2.0, 0, 1)
    e /= e.sum() / OS ** 2                                # sum over pixels = 1
    return e.astype("f4"), len(sel), float(hi), [int(k[1]) for k in sel]


def main():
    cal, out, det = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
    inj = json.load(open(sys.argv[4])) if len(sys.argv) > 4 else None
    out.mkdir(parents=True, exist_ok=True)
    files = sorted(glob.glob(str(cal / f"*_{det}_cal.fits")))
    ref_hdr = fits.getheader(files[0], "SCI")
    tag = det + ((sys.argv[5] if len(sys.argv) > 5 else "_inj") if inj else "")
    if inj:
        shifts = json.load(open(out / f"{det}_meta.json"))["shifts"]
    else:
        fr = run_all(files, ref_hdr, [(0, 0)] * len(files))
        st = np.nanmedian(np.stack([f[0] for f in fr[:16]]), axis=0)
        sig = 1.4826 * np.nanmedian(np.abs(st - np.nanmedian(st)))
        sh = measure_shifts(st, [f[0] for f in fr], sig)
        shifts = [(a, b) for a, b, _, _ in sh]
        print("alignment: sources", sh[0][2], "max |shift| px", np.abs(np.array(shifts)).max().round(3), "scatter px", np.median([s[3] for s in sh]).round(3))
    fr = None                                             # free the first pass before the second
    fr = run_all(files, ref_hdr, shifts, inj, str(out / f"{det}_epsf.npy"))
    cube = np.stack([f[0] for f in fr]); mjd = [f[1] for f in fr]; zp = fr[0][2]; del fr
    if not inj:
        sh2 = measure_shifts(st, cube, sig)
        print("after alignment: max |shift| px", np.abs(np.array([s[:2] for s in sh2])).max().round(3))
        allst = np.nanmedian(cube, axis=0)
        np.save(out / f"{det}_static.npy", allst.astype("f4"))
        e, nst, conc, idx = build_psf(cube[::4], allst, 1.4826 * np.nanmedian(np.abs(allst - np.nanmedian(allst))))
        np.save(out / f"{det}_epsf.npy", e)
        print("PSF stars", nst, "compactness", round(conc, 3))
    ep = np.repeat([0, 1, 2], 16)
    diff = np.empty_like(cube)
    for k in range(3):
        diff[ep == k] = cube[ep == k] - np.nanmedian(cube[ep != k], axis=0)
    var = np.array([(1.4826 * np.nanmedian(np.abs(d - np.nanmedian(d)))) ** 2 for d in diff])
    # local noise excess: exposure-to-exposure scatter of the difference frames against the global noise
    z = diff / np.sqrt(var).astype("f4")[:, None, None]
    loc = 1.4826 * np.nanmedian(np.abs(z - np.nanmedian(z, axis=0)), axis=0)
    off = np.max([np.abs(np.nanmean(z[ep == k], axis=0)) for k in range(3)], axis=0)  # steady residual within an epoch
    core = ndi.uniform_filter(np.nan_to_num(loc, nan=9.0), 3) > 3
    steady = ndi.uniform_filter(np.nan_to_num(np.abs(np.nan_to_num(np.load(out / f"{det}_static.npy"))), nan=0), 3) > 40 * np.sqrt(var.mean())
    mask = ndi.binary_dilation(core, iterations=2) | ndi.binary_dilation(steady, iterations=3)
    diff[:, mask] = np.nan
    np.save(out / f"{tag}_diff.npy", diff)
    inside = np.isfinite(cube).sum(0) >= 24
    meta = dict(det=det, files=[Path(f).name for f in files], mjd=mjd, zp=zp, shifts=[list(map(float, s)) for s in shifts], var=var.tolist(), pad=PAD,
                masked_frac=float((mask & inside).sum() / inside.sum()), footprint_px=int(inside.sum()),
                unmasked_frac_of_pixels_exposures=float(np.isfinite(diff[:, inside]).mean()))
    json.dump(meta, open(out / f"{tag}_meta.json", "w"), indent=1)
    print(tag, "masked", round(meta["masked_frac"], 4), "valid pixel-exposures", round(meta["unmasked_frac_of_pixels_exposures"], 4),
          "noise MJy/sr", np.sqrt(var).min().round(5), np.sqrt(var).max().round(5), "zp", round(zp, 3))


if __name__ == "__main__":
    main()
