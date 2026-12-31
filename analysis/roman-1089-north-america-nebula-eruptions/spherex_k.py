"""J, H or K brightness of one star in single SPHEREx exposures of 2025-2026 (J 1.17 to 1.33, H 1.54 to 1.63, K 2.02 to 2.31 micron), fitted together with its 2MASS neighbours (flux scale of SPHEREx itself, 2MASS zero points); bright neighbours in the same cut-outs are the control.
usage: spherex_k.py <tools dir> <ra> <dec> <name> <2MASS dir with s*.csv> <out dir> [J|H|K] [magnitude of the star to start from, if 2MASS has none in that band]"""
import sys, csv, glob, io, json, re, urllib.parse
from pathlib import Path
import numpy as np, pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.special import erf
from scipy.interpolate import RegularGridInterpolator
sys.path.insert(0, sys.argv[1]); import fetch
ra, de, name = float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]; band = sys.argv[7] if len(sys.argv) > 7 else "K"; O = Path(sys.argv[6]) / (name if band == "K" else f"{name}_{band}"); O.mkdir(parents=True, exist_ok=True); DET, LO, HI, W1, W2, ZERO, COL = dict(K=(3, 1.65, 2.44, 2.02, 2.31, 666.7, 2), J=(2, 1.10, 1.65, 1.17, 1.33, 1594., 0), H=(2, 1.10, 1.65, 1.54, 1.63, 1024., 1))[band]; g1 = lambda u, c, s: .5 * (erf((u + .5 - c) / s / 2 ** .5) - erf((u - .5 - c) / s / 2 ** .5))
def frac(s):
    """place of the star between the two sides of the footprint, 0 to 1 on each axis"""
    v = np.array([float(x) for x in s.split()[2:10]]).reshape(4, 2); q = np.c_[(v[:, 0] - ra) * np.cos(np.radians(de)), v[:, 1] - de]; return np.linalg.solve(np.c_[q[1] - q[0], q[3] - q[0]], -q[0])
def wave(h, x, y):
    t = h["WCS-WAVE"].data[0]; H = h["IMAGE"].header; X, Y = x + 1 - H["CRPIX1A"], y + 1 - H["CRPIX2A"]; V = np.asarray(t["VALUES"]).reshape(len(t["Y"]), len(t["X"]), 2); return RegularGridInterpolator((np.asarray(t["Y"], float), np.asarray(t["X"], float)), V, bounds_error=False, fill_value=None)([[Y, X]])[0]
f = O / "obs.csv"
if not f.exists():
    b = fetch.get("https://irsa.ipac.caltech.edu/TAP/sync?" + urllib.parse.urlencode(dict(QUERY=f"SELECT obs_id,t_min,access_url,s_region FROM spherex.obscore WHERE energy_bandpassname='SPHEREx-D{DET}' AND CONTAINS(POINT('ICRS',{ra},{de}),s_region)=1", FORMAT="csv", LANG="ADQL", MAXREC=5000)), timeout=600)
    if not b.startswith(b"obs_id"): raise SystemExit("BAD REPLY " + b[:300].decode("utf-8", "replace"))
    f.write_bytes(b)
E = list(csv.DictReader(open(f))); print(name, band, f"exposures of detector {DET} that hold the star:", len(E), flush=True)
S = pd.concat([pd.read_csv(q) for q in sorted(glob.glob(sys.argv[5] + "/s*.csv"))], ignore_index=True).drop_duplicates(["ra", "dec"]); S["K"] = pd.to_numeric(S[band.lower() + "_m"], errors="coerce"); q = np.hypot((S.ra - ra) * np.cos(np.radians(de)), S.dec - de) * 3600 < 1.5
if len(sys.argv) > 8:
    S.loc[q, "K"] = float(sys.argv[8])
S = S[S.K.notna() & ((S.ph_qual.str[COL] != "U") | (q & (len(sys.argv) > 8))) & (abs(S.dec - de) < .03) & (abs(S.ra - ra) * np.cos(np.radians(de)) < .03)].reset_index(drop=True); sep = np.hypot((S.ra - ra) * np.cos(np.radians(de)), S.dec - de) * 3600; me = int(sep.idxmin()); assert sep[me] < 1.5, "star not in 2MASS"
near = lambda i: np.hypot((S.ra - S.ra[i]) * np.cos(np.radians(de)), S.dec - S.dec[i]) * 3600; con = [i for i in S.index[S.K.between(9, 14 if band == "J" else 12.5)] if i != me and sep[i] > 25 and sep[i] < 80 and not ((near(i) < 12) & (near(i) > .1) & (S.K < S.K[i] + 1)).any()]; con = sorted(con, key=lambda i: S.K[i])[:4]; print("2MASS stars", len(S), f"| star {band} to start from", S.K[me], f"| controls {band}", S.K[con].tolist(), flush=True); R = []
for e in E:
    u = frac(e["s_region"])
    if not any(W1 - .02 < LO * (HI / LO) ** v < W2 + .02 for v in (u[1], 1 - u[1])): continue
    f = O / f"{e['obs_id']}.fits"
    if not f.exists():
        try:
            b = fetch.get(e["access_url"], timeout=300).decode(); url = re.search(r"https://irsa[^<]*level2_[^<]*D" + str(DET) + r"_spx[^<]*\.fits", b).group(0); f.write_bytes(fetch.get(f"{url}?center={ra},{de}&size=0.05deg", timeout=300))
        except fetch.HostBlocked: raise
        except Exception as x: print(e["obs_id"], "NOT READ", repr(x)[:120], flush=True); continue
    h = fits.open(f); H = h["IMAGE"].header; im = h["IMAGE"].data - h["ZODI"].data; w = WCS(H); x, y = w.all_world2pix(np.c_[S.ra, S.dec], 0).T; sr = np.abs(np.linalg.det(w.pixel_scale_matrix)) * (np.pi / 180) ** 2; F = ZERO * 10 ** (-.4 * S.K.values) / 1e6 / sr; J, I = np.indices(im.shape); fg = h["FLAGS"].data; bad = ~np.isfinite(im) | (fg & ((1 << 1) | (1 << 2) | (1 << 6) | (1 << 7) | (1 << 11)) != 0)
    for i, kind in [(me, "star")] + [(j, "control") for j in con]:
        if not (4 < x[i] < im.shape[1] - 5 and 4 < y[i] < im.shape[0] - 5): continue
        wl, bw = wave(h, x[i], y[i]); c = (np.abs(I - x[i]) <= 5) & (np.abs(J - y[i]) <= 5) & ~bad; r = dict(kind=kind, k2mass=float(S.K[i]), obs=e["obs_id"], year=2000 + (float(e["t_min"]) - 51544.5) / 365.25, wl=float(wl), masked=bool(bad[int(round(y[i])), int(round(x[i]))]))
        if W1 <= wl <= W2 and c.sum() > 60 and not r["masked"]:
            best = None
            for s in np.arange(.35, .85, .05):
                P = [F[k] * np.outer(g1(np.arange(im.shape[0]), y[k], s), g1(np.arange(im.shape[1]), x[k], s)) for k in range(len(F))]; nb = np.sum([p for k, p in enumerate(P) if k != i], 0); T = np.c_[P[i][c], nb[c], np.ones(c.sum())]; a, *_ = np.linalg.lstsq(T, im[c], rcond=None); q = im[c] - T @ a; v = np.median(np.abs(q))
                if best is None or v < best[0]: best = (v, s, a, float((np.linalg.inv(T.T @ T)[0, 0] * q.var()) ** .5))
            v, s, a, ea = best; r.update(ratio=float(a[0]), err=ea, width=float(s), K=float(S.K[i] - 2.5 * np.log10(max(a[0], 1e-3))))
        R.append(r)
R = pd.DataFrame(R); R.to_csv(O / "spherex_k.csv", index=False); G = R[R.K.notna()] if "K" in R else R.iloc[:0]; print("exposures measured: star", int((G.kind == "star").sum()), "controls", int((G.kind == "control").sum()), "| masked core: star", int((R.masked & (R.kind == "star")).sum()))
for (kd, k0), g in G.groupby(["kind", "k2mass"]): print(f"{kd:8s} {band} before {k0:.2f} | SPHEREx {band} median {g.K.median():.2f} scatter {g.K.std():.2f} n {len(g)} | change {g.K.median() - k0:+.2f} | by half year", {round(float(q), 1): round(float(v), 2) for q, v in g.groupby((g.year * 2).round() / 2).K.median().items()})
