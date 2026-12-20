"""After red team r1 (A7): equally spaced triplets, position from the whole triplet, and the time-stamp test of f against 432 - f.
usage: triplet.py <lc_dir> <cut_dir> <alias.json> <out.json>"""
import json, math, sys, warnings
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import median_filter
from scipy.optimize import least_squares
sys.path.insert(0, str(Path(__file__).resolve().parent))
import pixels, search  # noqa: E402
warnings.filterwarnings("ignore"); LC, CUT = Path(sys.argv[1]), Path(sys.argv[2]); AL = json.load(open(sys.argv[3])); out = {}


def curves(t):
    L = []
    for s in pixels.STARS[t][3]:
        p = LC / f"hlsp_qlp_tess_ffi_s{s:04d}-{t:016d}_tess_v01_llc.fits"
        if p.exists():
            a, b, _ = search.clean(*search.load(p)); L.append((s, a - a.mean(), b - b.mean(), a.mean()))
    return L


def design(tt, F):
    return np.hstack([np.c_[np.cos(2 * np.pi * f * tt), np.sin(2 * np.pi * f * tt)] for f in F])


def gain(L, F):  # drop in chi2 / 2 = gain in log likelihood, amplitudes and phases free per sector
    g = 0
    for _, a, b, _ in L:
        B = design(a, F); c = np.linalg.lstsq(B, b, rcond=None)[0]; g += (b @ b - ((b - B @ c) ** 2).sum()) / 2 / b.var()
    return g


for t, c0, d0 in ((149850524, 143.468, 0.1), (429182005, 130.15, 0.29)):
    L = curves(t); C = np.arange(c0 - .35, c0 + .351, .004); best = max((gain(L, (c - d, c, c + d)), c, d) for c in C for d in np.arange(d0 - .02, d0 + .021, .004))
    best = max((gain(L, (c - d, c, c + d)), c, d) for c in np.arange(best[1] - .005, best[1] + .0051, .001) for d in np.arange(best[2] - .005, best[2] + .0051, .001)); g, c, d = best
    amp = {}
    for s, a, b, _ in L:
        q = np.linalg.lstsq(design(a, (c - d, c, c + d)), b, rcond=None)[0]; amp[s] = [round(float(np.hypot(q[2 * i], q[2 * i + 1])) * 1e6) for i in range(3)]
    Z = np.sum([search.norm_power(a, b)[0] for _, a, b, _ in L], 0); from scipy.stats import gamma
    pl = [float(gamma.sf(Z[abs(search.F - v) <= .02].max(), len(L))) for v in (c - d, c, c + d)]
    out[str(t)] = dict(centre=round(c, 3), spacing=round(d, 3), period_min=round(1440 / c, 2), frot=round(1 / AL[str(t)]["rotation"]["P_days"], 4), lnL_gain=round(g, 1), single_gain=round(max(gain(L, (v,)) for v in np.arange(c - .35, c + .35, .004)), 1), amp_ppm=amp, p_lobes=pl); print(t, out[str(t)], flush=True)
# position of TIC 149850524 from the triplet: each pixel is regressed on the star's own fitted triplet signal
t = 149850524; T = out[str(t)]; F3 = (T["centre"] - T["spacing"], T["centre"], T["centre"] + T["spacing"]); ra, de = pixels.STARS[t][:2]; pts, wt = [], []; rng = np.random.default_rng(1)
for s in pixels.STARS[t][3]:
    with fits.open(CUT / f"{t}_s{s:04d}.fits") as h:
        dd = h[1].data; tm = np.array(dd["TIME"], float); P = np.array(dd["FLUX"], float); q = np.array(dd["QUALITY"]); w = WCS(h[2].header)
    x0, y0 = map(float, w.all_world2pix(ra, de, 0)); g = np.isfinite(tm) & (q == 0) & np.isfinite(P).all((1, 2)) & (P.sum((1, 2)) != 0); tm, P = tm[g], P[g]; med = np.median(P, 0); P = P - np.median(P[:, med <= np.quantile(med, .4)], 1)[:, None, None]
    i, j = round(y0), round(x0); f = P[:, i - 1:i + 2, j - 1:j + 2].sum((1, 2)); y = f / median_filter(f, 217) - 1; k = abs(y) < 5 * 1.4826 * np.median(abs(y)); H = (P - median_filter(P, (217, 1, 1)))[k]; tm = tm[k] - tm[k].mean(); fm = np.median(P, 0); N = H.std(0); Y, X = np.mgrid[:fm.shape[0], :fm.shape[1]]
    star = np.maximum(fm - np.median(fm), 0) * (np.hypot(X - x0, Y - y0) < 2.5)

    def loc(F, plant=None):
        B = design(tm, F); G = H.reshape(len(tm), -1) if plant is None else (H + plant[:, None, None] * star).reshape(len(tm), -1); A = np.linalg.pinv(B) @ G; ap = A.reshape(-1, *fm.shape)[:, i - 1:i + 2, j - 1:j + 2].sum((1, 2)); m = B @ ap; M = (m @ G / (m @ m)).reshape(fm.shape)
        return least_squares(lambda q: ((q[0] * np.exp(-((X - q[1]) ** 2 + (Y - q[2]) ** 2) / 2 / q[3] ** 2) - M) / N).ravel(), [max(M[i, j], 1e-3), x0, y0, .9], bounds=([0, x0 - 5, y0 - 5, .5], [np.inf, x0 + 5, y0 + 5, 1.6])).x[1:3] - (x0, y0)
    o = loc(F3); sim = []
    for _ in range(30):
        sh = rng.uniform(-40, 40); sh += 4 * np.sign(sh); F = [v + sh for v in F3]; sim.append(loc(F, sum(a * 1e-6 * np.sin(2 * np.pi * v * tm + rng.uniform(0, 6.28)) for a, v in zip(T["amp_ppm"][s], F))))
    sim = np.array(sim); dlt = o - np.median(sim, 0); e = 21 * float(np.mean(1.4826 * np.median(abs(sim - np.median(sim, 0)), 0))); a, b = w.all_pix2world(x0 + dlt[0], y0 + dlt[1], 0); pts.append([(a - ra) * 3600 * math.cos(math.radians(de)), (b - de) * 3600]); wt.append(e ** -2); print(s, np.round(pts[-1], 1), round(e, 1), flush=True)
pts, wt = np.array(pts), np.array(wt); m = (pts * wt[:, None]).sum(0) / wt.sum(); e = wt.sum() ** -.5; r = float(np.hypot(*m)); out["position"] = dict(east_north=[round(float(v), 1) for v in m], radial=round(r, 1), err_per_axis=round(float(e), 1), p=float(math.exp(-(r / e) ** 2 / 2))); print(out["position"], flush=True)
# alias: shared frequency over the sectors, amplitude and phase free per sector
for t in (190600952, 170902706, 429182005):
    L = curves(t); f0 = {190600952: 121.53, 170902706: 126.937, 429182005: 130.434}[t]; best = lambda L, c: max(gain(L, (v,)) for v in np.arange(c - .025, c + .0251, .001)); r = dict(dlnL=round(best(L, f0) - best(L, 432 - f0), 1), planted_f=[], planted_alias=[]); rng = np.random.default_rng(t)
    for nm, hyp in (("planted_f", 0), ("planted_alias", 1)):
        for _ in range(12):
            c = f0 + rng.uniform(3, 12); ft = 432 - c if hyp else c; Q = []
            for s, a, b, t0 in L:
                A = np.hypot(*np.linalg.lstsq(design(a, (f0,)), b, rcond=None)[0]); Q.append((s, a, b + A * np.sin(2 * np.pi * ft * a + rng.uniform(0, 6.28)), t0))
            r[nm].append(round(best(Q, c) - best(Q, 432 - c), 1))
    out[f"alias_{t}"] = dict(f=f0, dlnL=r["dlnL"], planted_f=[min(r["planted_f"]), max(r["planted_f"])], planted_alias=[min(r["planted_alias"]), max(r["planted_alias"])]); print(t, out[f"alias_{t}"], flush=True)
json.dump(out, open(sys.argv[4], "w"), indent=0)
