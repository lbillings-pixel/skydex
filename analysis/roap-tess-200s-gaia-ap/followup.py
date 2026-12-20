"""Follow-up of every star in stars.json, QLP light curves of all searched sectors (no new data).
1. peaks: the strongest peak at 60-216 /d is fitted (shared frequency, free amplitude and phase per sector) and removed, repeatedly, until the summed power has p > 1e-6.
2. alias: gain in log likelihood of f over 432 - f, summed over the star's claimed frequencies (sectors share the frequency), and the same for 12 planted signal sets of each kind. Decided only if the star's value lies in the range of one kind and not of the other.
3. rotation: strongest period 0.33-14 d in the undetrended flux (SAP, 3rd-order trend per sector removed). 4. side lobes of each claimed peak at +-1, 2 rotation frequencies, chance from 1,000 random offsets.
usage: followup.py <lc_dir> <stars.json> <s_targets.json> <out.json> [workers]"""
import json, math, sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from astropy.timeseries import LombScargle
from scipy.stats import gamma
sys.path.insert(0, str(Path(__file__).resolve().parent)); import search  # noqa: E402


def design(a, F):
    return np.hstack([np.c_[np.cos(2 * np.pi * f * a), np.sin(2 * np.pi * f * a)] for f in F])


def gain1(L, c):  # single sine, closed form; c: array of frequencies
    g = np.zeros(len(c))
    for a, b in L:
        g += LombScargle(a, b, fit_mean=False, center_data=False, normalization="psd").power(c, method="slow") / b.var()
    return g


def peak(L, f, w=.03):
    c = np.arange(f - w, f + w + 1e-9, .001); g = gain1(L, c); k = int(g.argmax()); return float(c[k]), float(g[k])


def dl(L, fs):
    return sum(peak(L, f, .1)[1] - peak(L, 432 - f, .1)[1] for f in fs)  # 0.1 /d: barycentric time stamps shift the alias by up to 0.04 /d


def star(job):
    t, (ra, de, fs, _), secs, lc = job; L, raw = [], []
    for s in secs:
        tt, y = search.load(Path(lc) / f"hlsp_qlp_tess_ffi_s{s:04d}-{t:016d}_tess_v01_llc.fits"); a, b, _ = search.clean(tt, y); L.append((a - a.mean(), b - b.mean())); x = tt - tt.mean(); y = y / np.median(y); y = y - np.polyval(np.polyfit(x, y, 3), x); k = abs(y - np.median(y)) < 5 * 1.4826 * np.median(abs(y - np.median(y))); raw.append((x[k], y[k] - y[k].mean()))
    n = len(L); r = dict(sectors=secs, peaks=[]); Q = list(L); hi = search.F >= 60; Z0 = None
    for _ in range(15):
        Z = np.sum([search.norm_power(a, b)[0] for a, b in Q], 0); Z0 = Z if Z0 is None else Z0; k = int(np.argmax(np.where(hi, Z, 0))); p = float(gamma.sf(Z[k], n))
        if p > 1e-6:
            break
        f = peak(Q, float(search.F[k]))[0]; am = []; N = []
        for a, b in Q:
            B = design(a, [f]); c = np.linalg.lstsq(B, b, rcond=None)[0]; am.append(round(float(np.hypot(*c)) * 1e6, 1)); N.append((a, b - B @ c))
        Q = N; r["peaks"].append(dict(f=round(f, 3), p=p, amp_ppm=am))
    rng = np.random.default_rng(t); r["alias"] = dict(dlnL=round(dl(L, fs), 1)); sh = []
    A = [[float(np.hypot(*np.linalg.lstsq(design(a, [peak(L, f)[0]]), b, rcond=None)[0])) for a, b in L] for f in fs]
    for nm, hyp in (("planted_f", 0), ("planted_alias", 1)):
        v = []
        for _ in range(12):
            while True:
                d = rng.uniform(4, 30) * rng.choice([-1, 1]); g = [f + d for f in fs]
                if all(62 < x < 212 and all(abs(x - q["f"]) > .6 for q in r["peaks"]) for x in g):
                    break
            M = [(a, b.copy()) for a, b in L]
            for i, x in enumerate(g):
                ft = 432 - x if hyp else x
                for j, (a, b) in enumerate(M):
                    b += A[i][j] * np.sin(2 * np.pi * ft * a + rng.uniform(0, 6.283))
            v.append(round(dl(M, g), 1))
        r["alias"][nm] = [min(v), float(np.median(v)), max(v)]
    x, (a1, _, a2), (b1, _, b2) = r['alias']['dlnL'], r['alias']['planted_f'], r['alias']['planted_alias']; inf, ina = a1 <= x <= a2, b1 <= x <= b2
    r['alias']['verdict'] = 'f' if inf and not ina else '432-f' if ina and not inf else 'undecided'
    fr = np.arange(1 / 14, 3, .001); P = np.sum([LombScargle(a, b).power(fr) for a, b in raw], 0) / n; k = int(P.argmax()); fb = float(fr[k]); r["rotation"] = dict(P_days=round(1 / fb, 3), mean_power=round(float(P[k]), 3)); r["lobes"] = {}
    for f in fs:
        f0 = peak(L, f)[0]; Zr = np.sum([search.norm_power(a, b - design(a, [f0]) @ np.linalg.lstsq(design(a, [f0]), b, rcond=None)[0])[0] for a, b in L], 0); rd = lambda x: float(Zr[abs(search.F - x) <= .02].max())
        R = np.array([rd(f0 + rng.choice([-1, 1]) * rng.uniform(.1, 5)) for _ in range(1000)]); r["lobes"][str(f)] = {f"{h:+d}": [round(f0 + h * fb, 3), round(float((R >= rd(f0 + h * fb)).mean()), 3)] for h in (-2, -1, 1, 2)}
    return t, r


if __name__ == "__main__":
    S = json.load(open(sys.argv[2])); U = {r["tic"]: [s[0] for s in r["sectors"]] for r in json.load(open(sys.argv[3])) if r["n"]}; out = {}
    with ProcessPoolExecutor(int(sys.argv[5]) if len(sys.argv) > 5 else 12) as ex:
        for t, r in ex.map(star, [(int(k), v, U[int(k)], sys.argv[1]) for k, v in S.items()]):
            out[str(t)] = r; print(t, "sectors", len(r["sectors"]), "rotation", r["rotation"], "alias", r["alias"]); print("   peaks", [(p["f"], "%.0e" % p["p"], p["amp_ppm"]) for p in r["peaks"]]); print("   lobes", r["lobes"])
    json.dump(out, open(sys.argv[4], "w"), indent=0)
