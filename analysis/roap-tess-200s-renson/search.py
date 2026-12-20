"""High-frequency search of 200-s QLP light curves (docs/prereg.md).
usage: search.py <lc_dir> <targets.json|controls.json> <out.json> [--permute SEED] [--inject SEED PPM] [--workers N]

Per sector: SAP flux, quality 0, divided by a 0.5 d running median, 5-sigma clip, amplitude spectrum 10-216 /d (step 0.01).
Power is divided by its local mean (median / ln 2 within 5 /d). Sectors are combined by summing normalised power: under noise the sum of n
sectors is Gamma(n). Candidate peaks: 60-216 /d, p < P_CUT. 216 /d is the Nyquist frequency: a true frequency F above it appears at 432 - F.
"""
import argparse, json, math
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.timeseries import LombScargle
from scipy.ndimage import median_filter
from scipy.stats import gamma

F = np.arange(10, 216, 0.01); LO = 60.0; P_CUT = 1e-8; P_REPEAT = 1e-3; TOL = 0.05


def load(p):
    with fits.open(p) as h:
        d = h[1].data; t = np.array(d["TIME"], float); y = np.array(d["SAP_FLUX"], float); q = np.array(d["QUALITY"])
    g = np.isfinite(t) & np.isfinite(y) & (q == 0) & (y > 0)
    return t[g], y[g]


def clean(t, y):
    if len(t) < 2000:
        return None
    y = y / median_filter(y, 217, mode="nearest") - 1
    s = 1.4826 * np.median(abs(y - np.median(y))); g = abs(y) < 5 * s
    return t[g], y[g], s


def norm_power(t, y):
    p = LombScargle(t, y - y.mean(), fit_mean=False, center_data=False, normalization="psd").power(F, method="fast", assume_regular_frequency=True)
    a2 = 4 * p / len(t)  # squared amplitude
    k = 50; edge = np.arange(0, len(F), k); med = np.array([np.median(a2[max(0, e - 500):e + 500]) for e in edge]) / math.log(2)
    m = np.interp(np.arange(len(F)), edge, med)
    return a2 / m, np.sqrt(a2), np.sqrt(m)


def star(job):
    tic, sectors, lc, perm, inj = job; rng = np.random.default_rng([tic, perm or 0, inj[0] if inj else 0]); Z, A, M, used = [], [], [], []; truth = None
    if inj:
        truth = [float(rng.uniform(65, 240)), inj[1]]
    for s in sectors:
        p = Path(lc) / f"hlsp_qlp_tess_ffi_s{s:04d}-{tic:016d}_tess_v01_llc.fits"
        if not p.exists():
            continue
        t, y = load(p)
        if inj:  # 158.4-s effective integration after cosmic-ray trimming is ignored: the full 200 s smearing is applied
            w = truth[0] * 200 / 86400; y = y * (1 + truth[1] * 1e-6 * np.sinc(w) * np.sin(2 * np.pi * truth[0] * t + rng.uniform(0, 6.28)))
        c = clean(t, y)
        if c is None:
            continue
        t, y, sd = c
        if perm:
            y = rng.permutation(y)
        z, a, m = norm_power(t, y); Z.append(z); A.append(a); M.append(m); used.append([s, len(t), round(sd * 1e6, 1)])
    if not Z:
        return dict(tic=tic, n=0)
    Z, A, M = map(np.array, (Z, A, M)); n = len(Z); S = Z.sum(0); hi = F >= LO; peaks = []
    for band in (hi, ~hi):  # the fast band has its own list, so slow pulsation cannot crowd it out (A2)
        S2 = np.where(band, S, 0)
        for _ in range(8):
            i = int(np.argmax(S2)); p = float(gamma.sf(S2[i], n))
            if p > P_CUT:
                break
            j = abs(F - F[i]) <= TOL; per = [float(math.exp(-Z[k][j].max())) for k in range(n)]
            best = int(np.argmin(per)); rest = [k for k in range(n) if k != best]
            rep = float(gamma.sf(Z[rest].sum(0)[j].max(), n - 1)) if rest else None
            peaks.append(dict(f=round(float(F[i]), 3), p=p, amp_ppm=round(float(np.sqrt((A[:, i] ** 2).mean()) * 1e6), 1), per_sector_p=per, p_without_best=rep))
            S2[abs(F - F[i]) < 0.5] = 0
    top = float(S[hi].max()); ip = int(np.argmax(np.where(hi, S, 0)))
    return dict(tic=tic, n=n, sectors=used, peaks=peaks, top_f=round(float(F[ip]), 3), top_p=float(gamma.sf(top, n)),
                noise_ppm=round(float(np.sqrt(1 / (1 / np.median(M[:, hi], axis=1) ** 2).sum()) * 1e6), 2), truth=truth)


if __name__ == "__main__":
    a = argparse.ArgumentParser(); a.add_argument("lc"); a.add_argument("stars"); a.add_argument("out"); a.add_argument("--permute", type=int, default=0)
    a.add_argument("--inject", nargs=2, type=int); a.add_argument("--workers", type=int, default=10); a = a.parse_args()
    d = json.load(open(a.stars)); L = [(int(k), v) for k, v in d.items()] if isinstance(d, dict) else [(t["tic"], t["sectors"]) for t in d]
    with ProcessPoolExecutor(a.workers) as ex:
        R = list(ex.map(star, [(t, s, a.lc, a.permute, a.inject) for t, s in L if s], chunksize=4))
    json.dump(R, open(a.out, "w")); R = [r for r in R if r["n"]]
    hit = [r for r in R if any(p["f"] >= LO for p in r["peaks"])]
    print("stars", len(R), "with a peak at >= 60 /d", len(hit))
