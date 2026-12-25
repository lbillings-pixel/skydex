"""Synthetic colours of M4-T8 field dwarfs (SpeX prism spectra of the SPLAT library) and of white dwarfs (Montreal cooling tables), in the bands used here.
Hubble bands are Vega magnitudes (PHATTER), Webb bands AB. Filter curves and Vega zero points: SVO filter service.
usage: colours.py <spec dir> <filter dir> <wd dir> <out.json>"""
import gzip, io, json, sys, warnings
from pathlib import Path
import numpy as np
from astropy.io import fits
warnings.filterwarnings("ignore")
S, F, D, out = map(Path, sys.argv[1:5]); BANDS = ("F475W", "F814W", "F110W", "F160W", "F090W", "F150W", "F212N"); VEGA = BANDS[:4]; ZP = {b: float(v["ZeroPoint"]) for b, v in json.load(open(F / "zp.json")).items()}; CURVE = {b: np.loadtxt(F / f"{b}.dat") for b in BANDS}

def mag(b, lam, flam):
    """Photon-weighted magnitude; lam in Angstrom, flam in any linear unit per Angstrom. None if the spectrum leaves out more than 2% of the curve."""
    x, t = CURVE[b].T; t = np.clip(t, 0, None); dx = np.gradient(x); inside = (x >= lam[0]) & (x <= lam[-1])
    if (t * dx * x)[~inside].sum() > .02 * (t * dx * x).sum(): return None
    f = np.interp(x, lam, flam); num, den = (f * t * x * dx)[inside].sum(), (t * dx / x)[inside].sum() * 2.998e18; z = ZP[b] if b in VEGA else 3631.
    return -2.5 * np.log10(num / den / (z * 1e-23)) if num > 0 else None

R = dict(dwarfs=[], wd=[])
for n, s, q, f, path, size in json.load(open(S / "pick.json")):
    a = fits.open(io.BytesIO(gzip.open(S / "fits" / (f + ".gz")).read()))[0].data.astype(float); lam, fl = a[0] * 1e4, a[1]; g = np.isfinite(fl) & np.isfinite(lam); lam, fl = lam[g], fl[g]
    R["dwarfs"].append(dict(type=s, num={"M": 0, "L": 10, "T": 20}[s[0]] + float(s[1:4]), snr=q, **{b: mag(b, lam, fl) for b in BANDS}))
# White dwarfs: absolute AB magnitudes of the tables in SDSS u-z, Pan-STARRS y, 2MASS J H Ks, WISE W1; F_nu interpolated in log wavelength.
for name in ("Table_DA", "Table_DB"):
    L = open(D / name).read().splitlines()
    for l in L[2:]:
        v = l.split()
        if len(v) < 40: continue
        te, lg, m = map(float, v[:3]); M = list(map(float, v[5:-1])); age = float(v[-1])  # U B V R I J H Ks | Y J H K | W1-4 | S3.6-8 | u g r i z | g r i z y | ...
        j, h, k, w1, (u, g, r, i, z), y = M[5], M[6], M[7], M[12], M[20:25], M[29]; ab = [u, g, r, i, z, y, j + .91, h + 1.39, k + 1.85, w1 + 2.70]; lam = np.array([3557, 4702, 6176, 7490, 8947, 9633, 12350, 16620, 21590, 33526.]); ln = np.linspace(np.log(3300), np.log(33000), 3000); fn = 10 ** (-.4 * (np.interp(ln, np.log(lam), ab) + 48.6)); la = np.exp(ln)
        R["wd"].append(dict(grid=name[-2:], teff=te, logg=lg, mass=m, age=age, **{b: mag(b, la, fn * 2.998e18 / la ** 2) for b in BANDS}))
json.dump(R, open(out, "w"))
E = R["dwarfs"]; col = (("F814W", "F110W"), ("F110W", "F160W"), ("F090W", "F150W"), ("F150W", "F212N"), ("F160W", "F150W"))
print("type  n   " + "  ".join(f"{a}-{b}" for a, b in col) + "   (median, 5-95%)")
for k in range(4, 29):
    s = [e for e in E if int(e["num"]) == k]; o = []
    for a, b in col:
        v = [e[a] - e[b] for e in s if e[a] is not None and e[b] is not None]; o.append("%5.2f %5.2f..%5.2f (%d)" % (np.median(v), *np.percentile(v, (5, 95)), len(v)) if v else "   -")
    print("MLT"[k // 10] + str(k % 10), len(s), "  ".join(o))
for g in ("DA", "DB"):
    for e in R["wd"]:
        if e["grid"] == g and e["logg"] == 8.0 and e["teff"] in (2500, 3000, 3500, 4000, 4500, 5000, 6000, 8000, 10000, 15000, 30000): print(g, e["teff"], round(e["age"] / 1e9, 2), "M814 %.2f" % e["F814W"], "F475W-F814W %.2f F814W-F110W %.2f F110W-F160W %.2f F090W-F150W %.2f F814W-F090W %.2f" % (e["F475W"] - e["F814W"], e["F814W"] - e["F110W"], e["F110W"] - e["F160W"], e["F090W"] - e["F150W"], e["F814W"] - e["F090W"]))
