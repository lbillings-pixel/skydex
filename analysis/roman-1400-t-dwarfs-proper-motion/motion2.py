"""Motion test with amendment A2 (docs/prereg_motion.md).
usage: motion2.py lists <roman cat dir> <video dir> <lists.npz>
       motion2.py cal|eval <pairs.npz> <lists.npz> <sigma2.json> <out.json> [min offset arcsec] [n sigma]
Prints group statistics of galaxies, of the M0-M3 box and of random places only."""
import glob, json, sys
import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import beta
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from motion import BANDS, ZP, video, xy

def lists(cat, vdir, out):
    import pyarrow.parquet as pq
    V = video(vdir); L = {"video": xy(V["RA2000"], V["DEC2000"]), "videoJ": xy(V["J_ALPHA_J2000"], V["J_DELTA_J2000"])[(V["J_MAG_APER_2"] > 10) & (V["J_MAG_APER_2"] < 24.2)]}
    for b in ("f129", "f146"):
        o = []
        for f in glob.glob(cat + f"/r0140001*_{b}.parquet"):
            r, d, a, e = (c.to_numpy(zero_copy_only=False) for c in pq.read_table(f, columns=["ra_psf", "dec_psf", "psf_flux", "psf_flux_err"]).columns)
            k = np.isfinite(r) & np.isfinite(d) & (a > 5 * e) & (r > 33.75) & (r < 37.25) & (d > -5.7) & (d < -3.9); o.append(np.c_[xy(r[k], d[k]), a[k]])
        L[b] = np.concatenate(o)
    np.savez(out, **L); print({k: v.shape for k, v in L.items()})

def lag(ra=35.5, de=-4.85):
    """Unit vector (east, north) of the apparent motion of stars that lag Galactic rotation (towards l = 270, b = 0)."""
    G = np.array([[-.0548755604, -.8734370902, -.4838350155], [.4941094279, -.4448296300, .7469822445], [-.8676661490, -.1980763734, .4559837762]])
    v = -G[1]; a, d = np.radians([ra, de]); u = np.array([v @ [-np.sin(a), np.cos(a), 0], v @ [-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)]]); return u / np.hypot(*u)
LAG = lag()

def run(mode, pz, lz, sj, out, dmin=".25", ns="5"):
    dmin, ns = float(dmin), float(ns); A = np.load(pz)["A"]; A = A[A[:, 0] == 0]; ra, de = A[:, 16], A[:, 17]
    par = (np.floor(ra * 10) + np.floor(de * 10)).astype(int) % 2; want = 0 if mode == "cal" else 1; A = A[par == want]
    vid, ext, fw, mJ, mH, mY, mK = A[:, 1:8].T; o = {"J": A[:, 8:10], "H": A[:, 10:12], "Y": A[:, 12:14]}; d146, bl, ra, de = A[:, 14:].T; mag = {"J": mJ, "H": mH, "Y": mY}
    e = ext > .5; third = json.load(open(sj))["compact_fwhm"] if mode == "eval" else float(np.nanpercentile(fw[e], 100 / 3)); comp = e & (fw < third)
    if mode == "cal":   # A2.1: bins need 200 objects, so the few odd bright "compact galaxies" no longer set the curve
        S = {"compact_fwhm": third}
        for b in BANDS:
            ms, ss = [], []
            for x in np.arange(19.5, 25.6, .25):
                k = comp & (abs(mag[b] - x) < .125) & np.isfinite(o[b][:, 0]) & (bl == 0)
                if k.sum() >= 200: r = o[b][k]; ms.append(float(x)); ss.append(float(np.mean(1.4826 * np.median(abs(r - np.median(r, 0)), 0))))
            S[b] = {"m": ms, "s": np.maximum.accumulate(ss).tolist()}
        json.dump(S, open(sj, "w"), indent=1)
    S = json.load(open(sj)); s = {b: np.maximum(np.interp(mag[b], S[b]["m"], S[b]["s"]), .035) for b in BANDS}
    R = {b: np.hypot(*o[b].T) for b in BANDS}; hasJ = np.isfinite(R["J"]) & np.isfinite(mJ); test = hasJ & (bl == 0)
    a = (R["J"] >= ns * s["J"]) & (R["J"] >= dmin); q = {}
    for b in ("H", "Y"):
        h = np.isfinite(R[b]) & np.isfinite(mag[b]); q[b] = (h, h & (R[b] >= 3 * s[b]) & (np.hypot(*(np.nan_to_num(o[b]) - np.nan_to_num(o["J"])).T) <= 3 * np.hypot(s[b], s["J"])))
    b_ = (q["H"][1] | ~q["H"][0]) & (q["Y"][1] | ~q["Y"][0]) & (q["H"][0] | q["Y"][0])   # A2.2: every band that has a position must agree
    c = d146 <= .06; g3 = a & b_ & c & test
    red = ~e & (np.abs((mY - ZP["Y"]) - (mJ - ZP["J"]) - .5) < .1) & (np.abs((mJ - ZP["J"]) - (mK - ZP["KS"]) - .85) < .15) & (mJ - ZP["J"] > 20.5)
    L = dict(np.load(lz)); L["videoJ"] = L["videoJ"][np.isfinite(L["videoJ"]).all(1)]; t146, tv = cKDTree(L["f146"][:, :2]), cKDTree(L["video"]); e_ = np.zeros(len(A), bool)
    # A2.3: old place empty now (F146), new place empty then (any VIDEO band); only for the groups that are reported
    def empty(new, old):
        r = np.hypot(*(new - old).T); x = t146.query_ball_point(old, .35); y = tv.query_ball_point(new, .5); ok = np.ones(len(new), bool)
        for n in range(len(new)):
            if r[n] > .45: ok[n] = not any(np.hypot(*(L["f146"][z, :2] - new[n])) > .15 for z in x[n]) and all(np.hypot(*(L["video"][z] - old[n])) < .3 for z in y[n])
        return ok
    J0 = xy(ra, de)   # VIDEO place; band-to-band differences are far below the 0.35 and 0.5 arcsec radii
    i = np.where(g3 & (e | red))[0]; e_[i] = empty(J0[i] + o["J"][i], J0[i]); res = {"min_offset": dmin, "n_sigma": ns, "compact_fwhm": third, "sigma_J": {str(x): round(float(max(np.interp(x, S["J"]["m"], S["J"]["s"]), .035)), 3) for x in (21, 22, 23, 23.7, 24.2)}}
    for name, g in (("A_all", e), ("A_compact", comp), ("B_red_stars", red)):
        res[name] = {}
        for lo, hi in ((0, 22), (22, 23), (23, 23.7), (23.7, 24.2), (0, 24.2)):
            k = g & (mJ >= lo) & (mJ < hi); n = len(np.unique(vid[k & test])); u = lambda m: len(np.unique(vid[k & m])); p = u(g3 & e_)
            res[name][f"{lo}-{hi}"] = dict(tested=n, untestable=round(1 - n / max(u(hasJ), 1), 3), a=u(test & a), abc=u(g3), all=p, rate=round(p / max(n, 1), 5), upper95=round(float(beta.ppf(.95, p + 1, max(n - p, 1))), 5))
        z = g & g3 & e_ & (mJ < 24.2); v, ix = np.unique(vid[z], return_index=True); w = o["J"][z][ix]
        away = int((w @ LAG < 0).sum()); n = res[name]["0-24.2"]["tested"]   # A2.5: false motions have no preferred direction, real ones lag Galactic rotation
        res[name]["direction"] = dict(expected_E_N=LAG.round(2).tolist(), along=len(w) - away, against=away, false_rate_2x_against=round(2 * away / n, 5), upper95=round(float(2 * beta.ppf(.95, away + 1, n - away)), 5))
        if len(w): res[name]["passes"] = dict(offsets=np.histogram(np.hypot(*w.T), [0, .3, .5, .75, 1, 1.5, 2.6])[0].tolist(), mean_direction_E_N=[round(float(x), 2) for x in (w / np.hypot(*w.T)[:, None]).mean(0)], isotropic_1sigma=round(float((2 * len(w)) ** -.5), 2))
    # C (A2.4): a Roman point source without a VIDEO partner put at random places, true sources competing for the pairing
    rng = np.random.default_rng(7); N = 300000; F = np.c_[rng.uniform(33.85, 37.15, N), rng.uniform(-5.4, -4.1, N)]
    F = F[(np.floor(F[:, 0] * 10) + np.floor(F[:, 1] * 10)).astype(int) % 2 == want]; P = xy(*F.T); t129, tj = cKDTree(L["f129"][:, :2]), cKDTree(L["videoJ"])
    P = P[t129.query(P)[0] < 6]; d, i = tj.query(P); X = L["videoJ"][i]; k = (d < 2.5) & (d > dmin) & (t129.query(X)[0] > d); r1 = k.sum(); P1, X1 = P[k], X[k]
    k2 = np.array([len(x) == 0 for x in t129.query_ball_point(P1, 1.5)], bool) & np.array([len(x) == 0 for x in t129.query_ball_point(X1, 1.5)], bool) if r1 else np.zeros(0, bool); k2[k2] = empty(P1[k2], X1[k2]); p = int(k2.sum())
    res["C_random_places"] = dict(places=len(P), paired=int(r1), all=p, rate=p / len(P), upper95=float(beta.ppf(.95, p + 1, len(P) - p)))
    json.dump(res, open(out, "w"), indent=1)
    for k, v in res.items():
        print(k, v if not isinstance(v, dict) or "0-22" not in v else ""); [print("  ", x, y) for x, y in v.items()] if isinstance(v, dict) and "0-22" in v else None
if __name__ == "__main__": lists(*sys.argv[2:]) if sys.argv[1] == "lists" else run(*sys.argv[1:])
