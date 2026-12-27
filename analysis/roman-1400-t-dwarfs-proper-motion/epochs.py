"""Checks after the first red-team review (amendment A7; cuts and list unchanged).
usage: epochs.py <the eight arguments of leak.py, the last being survivors.json> <VIDEO csv dir> <stack w> <stack c> <stack e> <out.json>
1. ratios: size of the Y and H shifts over the J shift, by tile, for moving point sources that do NOT pass the colour cuts. The VIDEO bands were not observed over the same years,
   so a real motion gives ratios away from 1. Selected with the motion test, its band agreement (3 combined sigma) widened by 40% of the J shift so that the ratio is not forced to 1.
2. places: every survivor refitted (round Gaussian) on every J stack that covers it, against compact galaxies within 3 arcmin on the same stack: shift, width, own date of the stack.
3. lost: sources that pass the colour cuts and fail the motion test, and why; the band-agreement rule again with the shifts put on a common time scale
   (ratio of the tile whose J stack covers the source; the better one of two in an overlap)."""
import json, math, sys
from pathlib import Path
import numpy as np
H = Path(__file__).resolve().parent; svf, vdir, *stk, out_ = sys.argv[8:14]; sys.argv = sys.argv[:9]; __file__ = str(H / "leak.py"); SRC = (H / "leak.py").read_text(encoding="utf8").split("# --- a. ordinary stars of the field")[0]
exec(SRC)
from motion import video
TOL = '<= 3 * np.hypot(s[b], s["J"])'; assert SRC.count(TOL) == 1; ns_ = dict(globals()); exec("def moved(A):" + SRC.split("def moved(A):")[1].split("def empty(")[0].replace(TOL, TOL + ' + .4 * r["J"]'), ns_); wide = ns_["moved"]
m = {b: M[b].copy() for b in BD}; s = {b: err[b].copy() for b in BD}
for b in ("f087", "f213"): m[b][~(s[b] < SIG / 3)] = np.nan
cov = np.isfinite(P["f087lim"]) & np.isfinite(P["f106lim"]) & np.isfinite(P["f146lim"]) & np.isfinite(P["f129f"]); sj = 1.6 * (.02 + .1 * 10 ** (.4 * (m["f129"] - 23.6)))
c = cuts(m, s, mJv - mHv, sj) & cov & (A[:, 4] < R["video_j_eso_max"]); mv = moved(A); SV = [r["video_row"] for r in json.load(open(svf))["rows"]]; vid = P["vid"].astype(int); assert sorted(vid[c & mv]) == sorted(SV)
o = {"J": A[:, 8:10], "H": A[:, 10:12], "Y": A[:, 12:14]}; sz = {b: np.hypot(*o[b].T) for b in o}; se = {b: sg(b, A[:, k]) for b, k in (("J", 4), ("H", 5), ("Y", 6))}
res = {}; ED = [0, 34.9625, 36.0375, 99]; OV = [(34.86, 35.07), (35.93, 36.14)]; tile = np.digitize(A[:, 16], ED) - 1; over = np.any([(A[:, 16] > a) & (A[:, 16] < b) for a, b in OV], 0)
w = wide(A) & ~c & (sz["J"] > .4); g_ = np.random.default_rng(7); res["ratios"] = {}
for b in ("Y", "H"):
    q = np.sum(o[b] * o["J"], 1) / sz["J"] ** 2
    for t, n in enumerate("west centre east".split()):
        x = q[w & (tile == t) & ~over & np.isfinite(q)]; bs = np.median(g_.choice(x, (2000, len(x))), 1); res["ratios"][f"{b} {n}"] = dict(ratio=round(float(np.median(x)), 3), error=round(float(bs.std()), 3), movers=len(x))
    x = q[w & over & np.isfinite(q)]; res["ratios"][f"{b} overlaps"] = dict(ratio=round(float(np.median(x)), 3), movers=len(x))
print(res["ratios"], flush=True)
# 2
from astropy.io import fits
from astropy.wcs import WCS
from scipy.optimize import least_squares
V = video(vdir); Jra, Jde = V["J_ALPHA_J2000"], V["J_DELTA_J2000"]; Gp = G["pairs"]; Gv = Gp[:, 1].astype(int); assert np.nanmax(abs(V["J_MAG_APER_2"][Gv] - Gp[:, 4])) < 1e-6
yr = lambda x: 2000 + (x - 51544.5) / 365.25; LOST = [int(v) for v in vid[c & ~mv]]; PL = {v: {} for v in SV}; CO = {v: [] for v in SV + LOST}; gg, qq = np.meshgrid(np.arange(-9, 10), np.arange(-9, 10)); rr = np.hypot(gg, qq) < 7.5
def gauss(d, x, y):
    """centre (pixels) and FWHM (arcsec) of a round Gaussian on a flat sky, first guess x, y"""
    for _ in range(2):
        a, b = int(round(x)), int(round(y))
        if not (12 < a < d.shape[1] - 12 and 12 < b < d.shape[0] - 12): return None
        z = d[b - 9:b + 10, a - 9:a + 10][rr].astype(float); X, Y_ = gg[rr] + a, qq[rr] + b; bg = np.median(z); n = 1.4826 * np.median(abs(z - bg)) + 1e-9; f = lambda p: (p[0] * np.exp(-((X - p[1]) ** 2 + (Y_ - p[2]) ** 2) / 2 / p[3] ** 2) + p[4] - z) / n
        r = least_squares(f, [max(z.max() - bg, n), x, y, 1.75, bg], bounds=([0, x - 3, y - 3, .8, -np.inf], [np.inf, x + 3, y + 3, 5, np.inf]), loss="soft_l1"); x, y = r.x[1:3]
    return x, y, r.x[3] * 2.3548 * .2
for name, f in zip("west centre east".split(), stk):
    with fits.open(f) as h: x_ = next(z for z in h if getattr(z, "data", None) is not None and z.data.ndim == 2); d = np.asarray(x_.data, np.float32); hd = x_.header; t0, t1 = yr(hd["MJD-OBS"]), yr(hd["MJD-END"]); WC = WCS(hd)
    for v in SV + LOST:
        i = int(np.where(vid == v)[0][0]); ra, de = Jra[v], Jde[v]; cd = math.cos(math.radians(de)); sep = lambda T, u: np.hypot((Jra[u] - ra) * cd, Jde[u] - de) * 3600; x, y = map(float, WC.all_world2pix(ra, de, 0))
        if not (20 < x < d.shape[1] - 20 and 20 < y < d.shape[0] - 20): continue
        z = d[int(y) - 40:int(y) + 41, int(x) - 40:int(x) + 41]; noise = 1.4826 * np.median(abs(z - np.median(z)))
        if not noise > .3: continue
        CO[v].append(name)
        if v in LOST: continue
        me = gauss(d, x, y)
        k = np.where((sep(0, Gv) < 180) & (Gp[:, 15] == 0) & (Gp[:, 4] > 20.5) & (Gp[:, 4] < 23.7) & (np.hypot(*Gp[:, 8:10].T) < .3))[0]; D = []
        for j in k:
            u = Gv[j]; a, b = WC.all_world2pix(Jra[u], Jde[u], 0); q = gauss(d, float(a), float(b))
            if q and q[2] < 2: sr, sd = WC.all_pix2world(q[0], q[1], 0); D.append(((Jra[u] - sr) * cd * 3600 + Gp[j, 8], (Jde[u] - sd) * 3600 + Gp[j, 9]))
        D = np.array(D); fr0 = np.median(D, 0); sr, sd = WC.all_pix2world(me[0], me[1], 0); off = np.array([(ra - sr) * cd * 3600 + A[i, 8], (de - sd) * 3600 + A[i, 9]]) - fr0
        st = np.where((sep(0, vid) < 300) & (A[:, 15] == 0) & (A[:, 4] > 20.) & (A[:, 4] < 22.5))[0]; W_ = [q[2] for q in (gauss(d, *map(float, WC.all_world2pix(Jra[vid[j]], Jde[vid[j]], 0))) for j in st) if q]
        PL[v][name] = dict(shift=[round(float(x), 3) for x in off], size=round(float(np.hypot(*off)), 3), galaxies=len(D), width=round(float(me[2]), 2), star_width=round(float(np.median(W_)), 2), date=round((t0 + t1) / 2, 2), half_range=round((t1 - t0) / 2, 2), years=round(2026.95 - (t0 + t1) / 2, 2))
        PL[v][name]["pm"] = [round(1000 * z / PL[v][name]["years"], 1) for z in PL[v][name]["shift"]]; print(v, f"cat {A[i, 8]:.3f} {A[i, 9]:.3f}", name, PL[v][name], flush=True)
res["places"] = {str(v): dict(catalogue_shift=[round(float(x), 3) for x in A[np.where(vid == v)[0][0], 8:10]], sigma=round(float(se["J"][np.where(vid == v)[0][0]]), 3), stacks=PL[v]) for v in SV}
# 3
rt = lambda b, t: res["ratios"][f"{b} {t}"]["ratio"]; L_ = []
def agree(i, scaled=None):
    """worst band disagreement over its limit (3 combined sigma); must be <= 1"""
    e = [np.hypot(*(o[b][i] / (rt(b, scaled) if scaled else 1) - o["J"][i])) / (3 * np.hypot(se[b][i], se["J"][i])) for b in ("H", "Y") if np.isfinite(sz[b][i])]; return round(float(max(e)), 2) if e else None
def ok_scaled(i):
    r = []
    for t in CO[int(vid[i])]:
        B2 = A[i:i + 1].copy()
        for b, k in (("H", 10), ("Y", 12)): B2[:, k:k + 2] /= rt(b, t)
        r.append((bool(moved(B2)[0]), agree(i, t)))
    return dict(passes_if_scaled=any(x[0] for x in r), agreement_scaled=min((x[1] for x in r if x[1] is not None), default=None))
for i in np.where(c & ~mv)[0]:
    big = bool(sz["J"][i] >= 5 * se["J"][i] and sz["J"][i] >= .3); bl = bool(A[i, 15] != 0); nob = not any(np.isfinite(sz[b][i]) for b in "HY")
    L_.append(dict(video_row=int(vid[i]), J_vega=round(float(mJv[i]), 2), shift=round(float(sz["J"][i]), 2), blended=bl, shift_large_enough=big, agreement=agree(i), **ok_scaled(i), f146_ok=bool(A[i, 14] <= .06), ra=round(float(A[i, 16]), 5), dec=round(float(A[i, 17]), 5), shift_ra_dec={b: [round(float(x), 3) for x in o[b][i]] for b in o}))
bk = [r for r in L_ if not r["blended"]]; res["lost"] = dict(pass_colour=int(c.sum()), pass_both=int((c & mv).sum()), fail_motion=len(L_), blended=sum(r["blended"] for r in L_), too_small=sum(not r["shift_large_enough"] for r in bk), large_but_failing=[r for r in bk if r["shift_large_enough"]])
res["survivors_failing_if_scaled"] = []; res["lost"]["pass_if_scaled"] = [r["video_row"] for r in L_ if r["passes_if_scaled"]]
for v in SV:
    i = int(np.where(vid == v)[0][0]); q = ok_scaled(i); res["places"][str(v)].update(q, Y_over_J=None if not np.isfinite(sz["Y"][i]) else round(float(o["Y"][i] @ o["J"][i] / sz["J"][i] ** 2), 3))
    if not q["passes_if_scaled"]: res["survivors_failing_if_scaled"].append(v)
json.dump(res, open(out_, "w"), indent=1); print(json.dumps(res["lost"], indent=0)); print("survivors failing if scaled", res["survivors_failing_if_scaled"])
