"""Motion test of docs/prereg_motion.md and its false-motion rate.
usage: motion.py pairs <roman cat dir> <video dir> <pairs.npz>     Roman F129 - VIDEO offsets per exposure, frame-corrected
       motion.py cal|eval <pairs.npz> <sigma.json> <out.json>       cal writes sigma.json; eval reads it (run once)
Only group statistics of galaxies and of the M0-M3 colour box are computed or printed; no other point source is listed."""
import csv, glob, json, sys
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
C0 = np.cos(np.radians(-4.85)); BANDS = ("J", "H", "Y"); ZP = {"Y": .947, "J": 1.192, "KS": 2.051}  # means of docs/zpcol.json, amendment A1
SHIFTS = [(20 * np.cos(a), 20 * np.sin(a)) for a in np.arange(8) * np.pi / 4]
xy = lambda ra, de: np.c_[(ra - 35.5) * 3600 * np.cos(np.radians(de)), (de + 4.85) * 3600]

def video(d):
    col = {}
    for f in sorted(glob.glob(d + "/v_*.csv")):
        for r in csv.DictReader(open(f)):
            for k, v in r.items():
                if k not in ("FIELDNAME", "ID"): col.setdefault(k, []).append(float(v) if v not in ("", "null") else np.nan)
    return {k: np.array(v) for k, v in col.items()}

def pairs(cat, vdir, out):
    import pyarrow.parquet as pq
    V = video(vdir); print("VIDEO rows", len(V["RA2000"]), flush=True)
    for b in ("Y", "J", "H", "KS"): V["m" + b] = np.where((V[b + "_MAG_APER_2"] > 10) & (V[b + "_MAG_APER_2"] < 40), V[b + "_MAG_APER_2"], np.nan)
    P = {b: xy(V[b + "_ALPHA_J2000"], V[b + "_DELTA_J2000"]) for b in BANDS}
    for b in BANDS: P[b][~np.isfinite(V["m" + b])] = np.nan
    j = np.where(np.isfinite(P["J"]).all(1))[0]; print("with J position", len(j)); X = P["J"][j]; tv = cKDTree(X)
    F = {}
    for f in glob.glob(cat + "/r0140001*_f146.parquet"):
        F.setdefault(Path(f).stem.split("_")[2], []).append(f)
    rd = lambda f, c: {k: v.to_numpy(zero_copy_only=False) for k, v in zip(c, pq.read_table(f, columns=c).columns)}
    f146 = []
    for f in sum(F.values(), []):
        t = rd(f, ["ra_psf", "dec_psf", "psf_flux", "psf_flux_err"])
        k = np.isfinite(t["ra_psf"]) & (t["psf_flux"] > 5 * t["psf_flux_err"]) & (t["ra_psf"] > 33.75) & (t["ra_psf"] < 37.25) & (t["dec_psf"] > -5.7) & (t["dec_psf"] < -3.9)
        f146.append(xy(t["ra_psf"][k], t["dec_psf"][k]))
    f146 = np.concatenate(f146); t146 = cKDTree(f146); print("F146 positions", len(f146), flush=True)
    rows = []
    for n, f in enumerate(sorted(glob.glob(cat + "/r0140001*_f129.parquet"))):
        t = rd(f, ["ra_psf", "dec_psf", "psf_flux", "psf_flux_err", "is_extended", "fwhm", "image_flags"])
        k = np.isfinite(t["ra_psf"]) & np.isfinite(t["dec_psf"]) & (t["psf_flux"] > 5 * t["psf_flux_err"])
        t = {a: b[k] for a, b in t.items()}; Q = xy(t["ra_psf"], t["dec_psf"])
        if len(Q) < 100: continue
        near = tv.query(Q, distance_upper_bound=2.5)[0] < 2.5
        if near.sum() < 100: continue
        tq = cKDTree(Q); lo, hi = Q.min(0) - 5, Q.max(0) + 5; loc = np.where(((X > lo) & (X < hi)).all(1))[0]
        for s, (sx, sy) in enumerate([(0, 0)] + SHIFTS):
            Xs = X[loc] + (sx, sy); ts = cKDTree(Xs); d, i = ts.query(Q, distance_upper_bound=2.5); ok = np.isfinite(d); q = np.where(ok)[0]; i = i[ok]
            back = tq.query(Xs[i])[1]; m = back == q; q, i = q[m], i[m]; v = j[loc[i]]; ext = t["is_extended"][q].astype(bool)
            if s == 0:
                off = {b: Q[q] - P[b][v] for b in BANDS}
                g = ext & (V["mJ"][v] > 20) & (V["mJ"][v] < 23) & (np.hypot(*off["J"].T) < .5)
                if g.sum() < 41: break
                tg = cKDTree(Q[q][g]); go = {b: off[b][g] for b in BANDS}
            else: off = {b: Q[q] - P[b][v] - (sx, sy) for b in BANDS}
            pt = q if s == 0 else q[~ext]; sel = np.arange(len(q)) if s == 0 else np.where(~ext)[0]
            nb = tg.query_ball_point(Q[pt], 180); cor = {b: np.full((len(pt), 2), np.nan) for b in BANDS}; ng = np.zeros(len(pt), int)
            for a, l in enumerate(nb):
                l = np.array(l, int)
                if s == 0 and len(l): l = l[np.hypot(*(Q[q][g][l] - Q[pt[a]]).T) > .01]
                ng[a] = len(l)
                if len(l) >= 40:
                    for b in BANDS: cor[b][a] = off[b][sel[a]] - np.nanmedian(go[b][l], 0)
            if s == 0: shift146 = np.nanmedian([x for x in (f146[t146.query(Q[q][g])[1]] - Q[q][g]) if np.hypot(*x) < .15] or [[0, 0]], 0)
            d146 = t146.query(Q[pt] + shift146)[0]; old = Q[pt] - cor["J"]; bl = np.zeros(len(pt), bool); fl = t["psf_flux"]
            for a in range(len(pt)):
                near = set(tq.query_ball_point(Q[pt[a]], 1.5)) | (set(tq.query_ball_point(old[a], 1.5)) if np.isfinite(old[a, 0]) else set())
                bl[a] = any(fl[x] > .1 * fl[pt[a]] for x in near if x != pt[a])
            vv = v[sel]
            rows.append(np.c_[np.full(len(pt), s), vv, t["is_extended"][pt].astype(float), t["fwhm"][pt], V["mJ"][vv], V["mH"][vv], V["mY"][vv], V["mKS"][vv],
                              cor["J"], cor["H"], cor["Y"], d146, bl, V["RA2000"][vv], V["DEC2000"][vv]])
        if n % 100 == 0: print(n, len(rows), flush=True)
    A = np.concatenate(rows).astype(np.float64); np.savez(out, A=A); print("rows", A.shape)

def sig(S, b, m): return np.maximum(np.interp(m, S[b]["m"], S[b]["s"]), .02)
def run(mode, pz, sj, out):
    A = np.load(pz)["A"]; S0, vid, ext, fw, mJ, mH, mY, mK = A[:, :8].T; o = {"J": A[:, 8:10], "H": A[:, 10:12], "Y": A[:, 12:14]}; d146, bl, ra, de = A[:, 14:].T
    par = (np.floor(ra * 10) + np.floor(de * 10)).astype(int) % 2; cell = par == (0 if mode == "cal" else 1)
    mag = {"J": mJ, "H": mH, "Y": mY}; e = ext > .5; third = float(np.nanpercentile(fw[(S0 == 0) & e], 100 / 3)); comp = e & (fw < third)
    if mode == "cal":
        S = {"compact_fwhm": third}
        for b in BANDS:
            ms, ss = [], []
            for x in np.arange(19.5, 25.6, .25):
                k = cell & (S0 == 0) & comp & (abs(mag[b] - x) < .125) & np.isfinite(o[b][:, 0]) & (bl == 0)
                if k.sum() >= 50: r = o[b][k]; ms.append(float(x)); ss.append(float(np.mean(1.4826 * np.median(abs(r - np.median(r, 0)), 0))))
            S[b] = {"m": ms, "s": np.maximum.accumulate(ss).tolist()}
        json.dump(S, open(sj, "w"), indent=1)
    S = json.load(open(sj)); s = {b: sig(S, b, mag[b]) for b in BANDS}
    test = cell & np.isfinite(o["J"][:, 0]) & np.isfinite(mJ) & (bl == 0); R = {b: np.hypot(*o[b].T) for b in BANDS}
    sH, sY = (np.where(np.isfinite(R[b]), s[b], np.inf) for b in ("H", "Y")); useH = sH <= sY; s2 = np.minimum(sH, sY); o2 = np.where(useH[:, None], o["H"], o["Y"])
    has2 = np.isfinite(s2); s2 = np.where(has2, s2, 9.); a = (R["J"] >= 5 * s["J"]) & (R["J"] >= .15)
    agree = np.hypot(*(np.nan_to_num(o2, nan=99.) - o["J"]).T) <= 3 * np.hypot(s2, s["J"]); b_ = has2 & (np.hypot(*np.nan_to_num(o2).T) >= 3 * s2) & agree; c = d146 <= .06
    V_ = lambda m, k: m - k; yj = V_(mY, ZP['Y']) - V_(mJ, ZP['J']); jk = V_(mJ, ZP['J']) - V_(mK, ZP['KS'])
    red = ~e & (yj > .4) & (yj < .6) & (jk > .7) & (jk < 1.) & (mJ - ZP['J'] > 20.5)
    bins = [(0, 22), (22, 23), (23, 23.7), (23.7, 24.2), (0, 24.2)]
    from scipy.stats import beta
    def rate(g):
        q = {}
        for lo, hi in bins:
            k = g & (mJ >= lo) & (mJ < hi); u = np.unique(vid[k & test] if g is not wrong else vid[k & test] * 10 + S0[k & test]); n = len(u)
            step = [k & test & a, k & test & a & b_, k & test & a & b_ & c]; key = vid * 10 + S0 if g is wrong else vid; cnt = [len(np.unique(key[x])) for x in step]
            nb = len(np.unique(key[k & cell & np.isfinite(o["J"][:, 0])])); p = cnt[2]
            q[f"{lo}-{hi}"] = dict(tested=n, untestable_blend=round(1 - n / max(nb, 1), 3), pass_a=cnt[0], pass_ab=cnt[1], pass_all=p, rate=p / max(n, 1), upper95=float(beta.ppf(.95, p + 1, n - p)) if n > p else 1.)
        return q
    wrong = (S0 > 0) & ~e; res = {"compact_fwhm": third, "sigma_J": {str(x): round(float(sig(S, "J", x)), 3) for x in (21, 22, 23, 23.7, 24.2)}, "A_all": rate((S0 == 0) & e), "A_compact": rate((S0 == 0) & comp), "B_red_stars": rate((S0 == 0) & red)}
    w = rate(wrong)   # wrong pairs per point source tested: divide by the point sources in the same cells and the 8 shifts
    npt = len(np.unique(vid[(S0 == 0) & ~e & test & (mJ < 24.2)])); res["C_wrong_pairs"] = dict(point_sources=npt, passes_8_shifts=w["0-24.2"]["pass_all"], per_source=w["0-24.2"]["pass_all"] / 8 / max(npt, 1))
    json.dump(res, open(out, "w"), indent=1)
    for k, v in res.items():
        if isinstance(v, dict) and "0-22" in v:
            print(k); [print("  ", x, {i: (round(j, 5) if isinstance(j, float) else j) for i, j in y.items()}) for x, y in v.items()]
        else: print(k, v)
if __name__ != "__main__": pass
elif sys.argv[1] == "pairs": pairs(*sys.argv[2:])
else: run(*sys.argv[1:])
