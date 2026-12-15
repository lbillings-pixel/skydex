"""POST HOC (after red-team round 1, 2026-12-15): WDJ174935.61-235500.63.
(1) Eccentricity profile at both periods (e up to 0.95, 48 periastron phases) with dark-companion mass and RV amplitude.
(2) Empirical FAP of the pre-registered 1-30 d scan: noise-only simulations on the star's own 70 transits (Gaussian,
    sign-flipped residuals, permuted normalised residuals), for the pre-registered e grid {0,0.3,0.6}x8 phases (1000
    each) and the circular grid (5000 each).
(3) Window geometry with an 18-pixel AL window (G < 16) and the sampling's spectral window at the 13.08/17.27 d beat.
Adapted from the red team's scratch scripts. Run from A_polluted_wd/: python short_period/posthoc2_1749.py
Output: short_period/out/posthoc2_1749.json"""
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import brentq

sys.path.insert(0, os.getcwd())
import dr4epoch as de  # noqa: E402
import search  # noqa: E402

SID = 4068499305485306240
S = pd.read_csv("data/s40.csv", dtype={"source_id": "int64"}).set_index("source_id").loc[SID]
nm = pd.read_csv("data/noise_model.csv")
k = int(np.clip(np.searchsorted(nm.g_hi.values, S.phot_g_mean_mag, side="right"), 0, len(nm) - 1))
d, sig, ndrop = search.prepare(f"data/ep/ep_{SID}.csv", float(nm.s_G.values[k]))
n = len(d)
W = 1 / sig ** 2
A5 = de.design5(d)
p5, _, r5, c5 = de.wls(A5, d.w.values, sig)
mwd, plx = 0.568, float(S.parallax)
out = {"n_transits": n, "chi2_5": float(c5), "chi2_5_nu": float(c5 / (n - 5))}


def mass(a0, P):
    Py = P / 365.25
    return brentq(lambda m: (Py ** 2 * (mwd + m)) ** (1 / 3) * m / (mwd + m) - a0 / plx, 1e-7, 10) * 1047.57


def K(a0, P, e):  # WD RV semi-amplitude / sin i, km/s
    return 2 * np.pi * a0 / plx * 1.495978707e8 / (P * 86400) / np.sqrt(1 - e ** 2)


ecc = []
for P0 in (13.0695, 17.267):
    for e in (0.0, 0.3, 0.5, 0.6, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95):
        best = (np.inf,)
        for P in P0 * np.exp(np.linspace(-0.003, 0.003, 61)):
            for ph in range(48 if e > 0 else 1):
                p, C, _, c = de.wls(de.design_orbit(d, P, e, ph / 48 * P / 365.25), d.w.values, sig)
                if c < best[0]:
                    best = (c, P, p, C)
        c, P, p, C = best
        a0 = de.thiele_innes_to_campbell(*p[5:9])[0]
        rng = np.random.default_rng(0)
        sa = np.std([de.thiele_innes_to_campbell(*x)[0] for x in rng.multivariate_normal(p[5:9], C[5:9, 5:9], 2000)])
        ecc.append(dict(P0=P0, e=e, P=float(P), dchi2=float(c5 - c), a0=float(a0), a0_err=float(sa),
                        m_MJ=float(mass(a0, P)), m_MJ_lo=float(mass(a0 - sa, P)), m_MJ_hi=float(mass(a0 + sa, P)),
                        K_kms=float(K(a0, P, e))))
        print(ecc[-1], flush=True)
out["ecc_profile"] = ecc

PG = np.exp(np.arange(np.log(1.0), np.log(30.0), 0.0004))


def chi2_many(A, Y):
    N = A.T @ (A * W[:, None])
    B = A.T @ (Y * W[:, None])
    return np.sum(Y ** 2 * W[:, None], 0) - np.sum(B * np.linalg.solve(N, B), 0)


def scan(Y, egrid, nph=8):
    best = np.full((len(PG), Y.shape[1]), np.inf)
    for i, P in enumerate(PG):
        for e in egrid:
            for ph in range(nph if e > 0 else 1):
                best[i] = np.minimum(best[i], chi2_many(de.design_orbit(d, P, e, ph / nph * P / 365.25), Y))
    return best


base = A5 @ p5
for egrid, nsim in (((0.0, 0.3, 0.6), 1000), ((0.0,), 5000)):
    rng = np.random.default_rng(1)
    Yg = base[:, None] + rng.normal(size=(n, nsim)) * sig[:, None]
    Yf = base[:, None] + r5[:, None] * rng.choice([-1.0, 1.0], size=(n, nsim))
    z = r5 / sig
    Yp = base[:, None] + np.column_stack([z[rng.permutation(n)] for _ in range(nsim)]) * sig[:, None]
    Y = np.column_stack([d.w.values, Yg, Yf, Yp])
    ds = chi2_many(A5, Y)[None, :] - scan(Y, egrid)
    mx = ds.max(0)
    loc = np.where((ds[1:-1, 0] > ds[:-2, 0]) & (ds[1:-1, 0] > ds[2:, 0]))[0] + 1
    pk = loc[np.argsort(-ds[loc, 0])][:4]
    r = dict(egrid=egrid, nsim=nsim, real_max=float(mx[0]), n_peaks=int(len(loc)),
             analytic_FAP=float(1 - (1 - stats.chi2.sf(mx[0], 4)) ** len(loc)),
             top_peaks=[(float(PG[i]), float(ds[i, 0])) for i in pk])
    for name, j in (("gauss", 1), ("signflip", 1 + nsim), ("perm", 1 + 2 * nsim)):
        r[name + "_FAP"] = float((np.sum(mx[j:j + nsim] >= mx[0]) + 1) / (nsim + 1))
    out["fap_" + ("egrid" if len(egrid) > 1 else "circular")] = r
    print(r, flush=True)

nb = pd.read_csv("short_period/out/r8_cones.csv")
nb = nb[(nb.target == SID) & (nb.source_id != SID)].sort_values("sep_arcsec")
ra0, dec0 = 267.39888000, -23.91746499
psi = d.theta.values
win = []
for _, b in nb.iterrows():
    dx = (b.ra - ra0) * np.cos(np.radians(dec0)) * 3600
    dy = (b.dec - dec0) * 3600
    dAL = np.sin(psi) * dx + np.cos(psi) * dy
    dAC = np.cos(psi) * dx - np.sin(psi) * dy
    hw_al, hw_ac = 18 / 2 * 0.0589, 12 / 2 * 0.1768
    win.append(dict(sep=float(b.sep_arcsec), G=float(b.phot_g_mean_mag),
                    in_window_18x12=int(((np.abs(dAL) < hw_al) & (np.abs(dAC) < hw_ac)).sum()),
                    in_window_1px_margin=int(((np.abs(dAL) < hw_al + 0.0589) & (np.abs(dAC) < hw_ac + 0.1768)).sum()),
                    min_abs_dAC=float(np.abs(dAC).min())))
out["window_18x12"] = win
out["window_corner_arcsec"] = float(np.hypot(18 / 2 * 0.0589, 12 / 2 * 0.1768))
t = d.dt.values * 365.25
f = np.linspace(1 / 200, 1.0, 200000)
Wf = np.abs(np.exp(2j * np.pi * f[:, None] * t[None, :]).sum(1)) / n
loc = np.where((Wf[1:-1] > Wf[:-2]) & (Wf[1:-1] > Wf[2:]))[0] + 1
top = loc[np.argsort(-Wf[loc])][:5]
beat = 1 / abs(1 / 13.0815 - 1 / 17.267)
i = np.argmin(np.abs(f - 1 / beat))
out["spectral_window"] = dict(top=[(float(1 / f[j]), float(Wf[j])) for j in top], beat_d=float(beat),
                              W_at_beat=float(Wf[i - 50:i + 50].max()), median=float(np.median(Wf)))
json.dump(out, open("short_period/out/posthoc2_1749.json", "w"), indent=1)
print(json.dumps({k: v for k, v in out.items() if k != "ecc_profile"}, indent=1))
