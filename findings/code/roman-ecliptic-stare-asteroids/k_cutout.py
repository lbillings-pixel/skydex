"""North-up, East-left cutouts of one tracked object on a fixed patch of sky at several epochs.

Usage: python -I k_cutout.py <oid> <det> <fov_arcsec> <outdir> <iexp> [<iexp> ...]
Writes <outdir>/epochN.webp (512 x 512). Pixels are data + dumo, resampled bilinearly through the same
catalogue-based sky -> pixel fit used for the photometry. The patch is centred on the object's mean
position over the listed exposures, so the object moves and the stars stay put.
"""
import os
import sys
import warnings

import asdf
import numpy as np
import pandas as pd
from PIL import Image, ImageDraw

warnings.filterwarnings("ignore")
RA0, DEC0 = 303.1875, -19.9726
N = 512


def gnom(ra, dec):
    a, d, a0, d0 = map(np.radians, (ra, dec, RA0, DEC0))
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    return (np.degrees(np.cos(d) * np.sin(a - a0) / c) * 3600,
            np.degrees((np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / c) * 3600)


def design(x, y, x0, y0):
    u, v = (np.ravel(x) - x0) / 300.0, (np.ravel(y) - y0) / 300.0
    return np.vstack([u ** i * v ** j for i in range(4) for j in range(4 - i)]).T


oid, det, fov, outdir = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
iexps = [int(a) for a in sys.argv[5:]]
os.makedirs(outdir, exist_ok=True)
E = pd.read_csv("k/k_exposures.csv").set_index("iexp")
Ob = pd.read_parquet("k/real_objects.parquet").set_index("oid")
Mem = pd.read_parquet("k/real_object_members.parquet")
m = Mem[Mem.oid == oid]
t = m.t_h.values
deg = int(Ob.loc[oid, "deg"])
cx, cy = np.polyfit(t - t.mean(), m.x.values, deg), np.polyfit(t - t.mean(), m.y.values, deg)
pos = [(np.polyval(cx, E.loc[i, "t_h"] - t.mean()), np.polyval(cy, E.loc[i, "t_h"] - t.mean())) for i in iexps]
xc, yc = np.mean([p[0] for p in pos]), np.mean([p[1] for p in pos])
scale = fov / N
jj, ii = np.mgrid[0:N, 0:N]
X = xc + (N / 2 - 0.5 - ii) * scale   # East to the left
Y = yc + (N / 2 - 0.5 - jj) * scale   # North up
for k, i in enumerate(iexps):
    e = E.loc[i]
    stem = f"{e.visit}_{int(e.exp):04d}_wfi{det:02d}_{e.filt}"
    cat = pd.read_parquet(f"kcat/{stem}_cat.parquet", columns=["ra_centroid", "dec_centroid", "x_centroid", "y_centroid", "kron_flux"])
    cat = cat[np.isfinite(cat.ra_centroid) & (cat.kron_flux > 2000)]
    sx, sy = gnom(cat.ra_centroid.values, cat.dec_centroid.values)
    x0, y0 = sx.mean(), sy.mean()
    A = design(sx, sy, x0, y0)
    cpx = np.linalg.lstsq(A, cat.x_centroid.values, rcond=None)[0]
    cpy = np.linalg.lstsq(A, cat.y_centroid.values, rcond=None)[0]
    with asdf.open(f"kcal/{stem}_cal.asdf", lazy_load=True, memmap=False) as af:
        rom = af.tree["roman"]
        img = np.asarray(rom["data"], dtype=np.float32) + np.asarray(rom["dumo"], dtype=np.float32)
    D = design(X, Y, x0, y0)
    px, py = (D @ cpx).reshape(N, N), (D @ cpy).reshape(N, N)
    fx, fy = np.floor(px).astype(int), np.floor(py).astype(int)
    ok = (fx >= 0) & (fy >= 0) & (fx < 4087) & (fy < 4087)
    fx, fy = np.clip(fx, 0, 4086), np.clip(fy, 0, 4086)
    wx, wy = px - fx, py - fy
    out = (img[fy, fx] * (1 - wx) * (1 - wy) + img[fy, fx + 1] * wx * (1 - wy) + img[fy + 1, fx] * (1 - wx) * wy + img[fy + 1, fx + 1] * wx * wy)
    out[~ok] = np.nan
    med = np.nanmedian(out)
    sig = 1.4826 * np.nanmedian(np.abs(out - med))
    s = np.arcsinh(np.clip((out - med) / sig, -2, None) / 3.0)
    s = np.clip((s - np.arcsinh(-2 / 3.0)) / (np.arcsinh(60 / 3.0) - np.arcsinh(-2 / 3.0)), 0, 1)
    im = Image.fromarray((np.nan_to_num(s) * 255).astype(np.uint8)).convert("RGB")
    d = ImageDraw.Draw(im)
    ox, oy = (N / 2 - 0.5) - (pos[k][0] - xc) / scale, (N / 2 - 0.5) - (pos[k][1] - yc) / scale
    r = 22
    for a, b in (((ox - r - 14, oy), (ox - r, oy)), ((ox + r, oy), (ox + r + 14, oy)), ((ox, oy - r - 14), (ox, oy - r)), ((ox, oy + r), (ox, oy + r + 14))):
        d.line([a, b], fill=(255, 210, 60), width=2)
    path = os.path.join(outdir, f"epoch{k + 1}.webp")
    im.save(path, "WEBP", quality=82, method=6)
    print(path, os.path.getsize(path), "bytes;", e.filt, "t_h", round(float(e.t_h), 3), "object at px", round(ox, 1), round(oy, 1))
