"""SPHEREx spectrum (1.1 to 5 micron) of one star from single exposures: flux in mJy per exposure, fitted together with its 2MASS neighbours; one steady neighbour is fitted the same way as a check. Method as in spherex_k.py, for all wavelengths.
usage: spherex_spec.py <tools dir> <ra> <dec> <name> <2MASS dir with s*.csv> <out dir> <detectors, e.g. 2,3,4,5,6> [older dirs with cut-outs of the same star, comma separated, or -] [keep-overflow]
keep-overflow (amendment A16, after the results of A15 were known): values with the flag OVERFLOW are kept instead of left out; written to spectrum_overflow.csv."""
import sys, csv, glob, re, urllib.parse
from pathlib import Path
import numpy as np, pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.special import erf
from scipy.interpolate import RegularGridInterpolator
sys.path.insert(0, sys.argv[1]); import fetch
ra, de, name = float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]; O = Path(sys.argv[6]) / name; O.mkdir(parents=True, exist_ok=True); KEEP = sys.argv[9:] == ["keep-overflow"]; OLD = [Path(q) for q in sys.argv[8].split(",")] if len(sys.argv) > 8 and sys.argv[8] != "-" else []; C = np.cos(np.radians(de))
g1 = lambda u, c, s: .5 * (erf((u + .5 - c) / s / 2 ** .5) - erf((u - .5 - c) / s / 2 ** .5))


def wave(h, x, y):
    t = h["WCS-WAVE"].data[0]; H = h["IMAGE"].header; X, Y = x + 1 - H["CRPIX1A"], y + 1 - H["CRPIX2A"]; V = np.asarray(t["VALUES"]).reshape(len(t["Y"]), len(t["X"]), 2)
    return RegularGridInterpolator((np.asarray(t["Y"], float), np.asarray(t["X"], float)), V, bounds_error=False, fill_value=None)([[Y, X]])[0]


S = pd.concat([pd.read_csv(q) for q in sorted(glob.glob(sys.argv[5] + "/s*.csv"))], ignore_index=True).drop_duplicates(["ra", "dec"]); S = S[(abs(S.dec - de) < .03) & (abs(S.ra - ra) * C < .03)].copy()
for b in "jhk": S[b] = pd.to_numeric(S[b + "_m"], errors="coerce")
S = S[S.k.notna()].reset_index(drop=True); S["h"] = S.h.fillna(S.k + .3); S["j"] = S.j.fillna(S.h + .8); sep = np.hypot((S.ra - ra) * C, S.dec - de) * 3600; me = int(sep.idxmin()); assert sep[me] < 1.5
near = lambda i: np.hypot((S.ra - S.ra[i]) * C, S.dec - S.dec[i]) * 3600; con = sorted([i for i in S.index[S.k.between(8, 12)] if sep[i] > 25 and sep[i] < 80 and not ((near(i) < 12) & (near(i) > .1) & (S.k < S.k[i] + 2)).any()], key=lambda i: S.k[i])[:1]
LW, FL = np.log([1.235, 1.662, 2.159]), np.log(np.c_[1594e3 * 10 ** (-.4 * S.j), 1024e3 * 10 ** (-.4 * S.h), 666.7e3 * 10 ** (-.4 * S.k)])
def flux(wl):
    """2MASS neighbours at any wavelength, mJy: straight lines in log flux and log wavelength, beyond K as the tail of a hot body"""
    l = np.log(wl); return np.exp([np.interp(l, LW, f) if l <= LW[2] else f[2] - 2 * (l - LW[2]) for f in FL])
print(name, "2MASS stars", len(S), "| K", round(S.k[me], 2), "| check star K", [round(S.k[i], 2) for i in con], flush=True); R = []
for det in map(int, sys.argv[7].split(",")):
    f = O / f"obs_D{det}.csv"
    if not f.exists():
        b = fetch.get("https://irsa.ipac.caltech.edu/TAP/sync?" + urllib.parse.urlencode(dict(QUERY=f"SELECT obs_id,t_min,access_url,s_region FROM spherex.obscore WHERE energy_bandpassname='SPHEREx-D{det}' AND CONTAINS(POINT('ICRS',{ra},{de}),s_region)=1", FORMAT="csv", LANG="ADQL", MAXREC=5000)), timeout=600)
        if not b.startswith(b"obs_id"): raise SystemExit("BAD REPLY " + b[:300].decode("utf-8", "replace"))
        f.write_bytes(b)
    E = list(csv.DictReader(open(f))); n0 = len(R)
    for e in E:
        f = O / f"D{det}_{e['obs_id']}.fits"; old = [q / f"{e['obs_id']}.fits" for q in OLD if (q / f"{e['obs_id']}.fits").exists()]
        if not f.exists() and old:
            with fits.open(old[0]) as h: same = int(h["IMAGE"].header.get("DETECTOR", 0)) == det
            if same: f.write_bytes(old[0].read_bytes())
        if not f.exists():
            try:
                b = fetch.get(e["access_url"], timeout=300).decode(); url = re.search(r"https://irsa[^<]*level2_[^<]*D" + str(det) + r"_spx[^<]*\.fits", b).group(0); f.write_bytes(fetch.get(f"{url}?center={ra},{de}&size=0.05deg", timeout=300))
            except fetch.HostBlocked: raise
            except Exception as x: print(det, e["obs_id"], "NOT READ", repr(x)[:120], flush=True); continue
        with fits.open(f) as h:
            H = h["IMAGE"].header; im = h["IMAGE"].data - h["ZODI"].data; w = WCS(H); x, y = w.all_world2pix(np.c_[S.ra, S.dec], 0).T; sr = np.abs(np.linalg.det(w.pixel_scale_matrix)) * (np.pi / 180) ** 2; J, I = np.indices(im.shape); fg = h["FLAGS"].data; bad = ~np.isfinite(im) | (fg & ((0 if KEEP else 1 << 1) | (1 << 2) | (1 << 6) | (1 << 7) | (1 << 11)) != 0)
            for i, kind in [(me, "star")] + [(j, "check") for j in con]:
                if not (4 < x[i] < im.shape[1] - 5 and 4 < y[i] < im.shape[0] - 5): continue
                wl, bw = wave(h, x[i], y[i]); c = (np.abs(I - x[i]) <= 5) & (np.abs(J - y[i]) <= 5) & ~bad; r = dict(kind=kind, k2mass=float(S.k[i]), det=det, obs=e["obs_id"], year=2000 + (float(e["t_min"]) - 51544.5) / 365.25, wl=float(wl), bw=float(bw), masked=bool(bad[int(round(y[i])), int(round(x[i]))]), flag="+".join(n for b, n in ((1, "OVERFLOW"), (2, "SUR_ERROR"), (6, "NONFUNC"), (7, "DICHROIC"), (11, "COLD")) if int(fg[int(round(y[i])), int(round(x[i]))]) >> b & 1))
                if c.sum() > 60 and not r["masked"]:
                    F = flux(wl) * 1e-9 / sr; F[i] = 1e-9 / sr; best = None  # 1 mJy in MJy/sr
                    for s in np.arange(.35, 1.15, .05):
                        P = [F[k] * np.outer(g1(np.arange(im.shape[0]), y[k], s), g1(np.arange(im.shape[1]), x[k], s)) for k in range(len(F))]; nb = np.sum([p for k, p in enumerate(P) if k != i], 0); T = np.c_[P[i][c], nb[c], np.ones(c.sum())]; a, *_ = np.linalg.lstsq(T, im[c], rcond=None); q = im[c] - T @ a; v = np.median(np.abs(q))
                        if best is None or v < best[0]: best = (v, s, a, float((np.linalg.pinv(T.T @ T)[0, 0] * q.var()) ** .5))
                    r.update(flux_mjy=float(best[2][0]), err=best[3], width=float(best[1]))
                R.append(r)
    pd.DataFrame(R).to_csv(O / ("spectrum_overflow.csv" if KEEP else "spectrum.csv"), index=False); print("detector", det, "exposures", len(E), "values", len(R) - n0, flush=True)
print("DONE", O / ("spectrum_overflow.csv" if KEEP else "spectrum.csv"))
