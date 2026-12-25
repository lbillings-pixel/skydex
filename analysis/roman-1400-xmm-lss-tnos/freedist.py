"""Fit a chain with the distance free from 0.5 to 300 au: transverse motion free, radial motion on a grid, the Sun's gravity
included, bound orbits only. Used on accepted chains, short arcs and planted asteroids.
usage: freedist.py <table.npz> <chains.json> <out.json>   (chains.json from run_search.py)"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from link import ARC, DE0, GM, MJD0, OBS, RA0, UTC2TDB  # noqa: E402

GRID = np.exp(np.linspace(np.log(0.5), np.log(300), 160))
VR = np.linspace(-0.9, 0.9, 13)  # radial velocity, fraction of the escape speed
a_, d_ = np.radians(RA0), np.radians(DE0)
EA = np.array([-np.sin(a_), np.cos(a_), 0]); ED = np.array([-np.sin(d_) * np.cos(a_), -np.sin(d_) * np.sin(a_), np.cos(d_)])
LOS = np.array([np.cos(d_) * np.cos(a_), np.cos(d_) * np.sin(a_), np.sin(d_)])
_o = None


def roman(t):
    global _o
    if _o is None:
        from scipy.interpolate import CubicSpline
        o = np.loadtxt(OBS, delimiter=",", skiprows=1); _o = CubicSpline(o[:, 0] - 2400000.5 - MJD0, o[:, 1:4])
    return _o(np.asarray(t) + UTC2TDB)


def chi2_curve(t, x, y, s):
    """lowest chi2 at each distance of GRID; t in days as in the tables, x, y, s in arcsec (tangent plane at RA0, DE0)"""
    tr = t.mean(); dt = t - tr; w = 1 / s ** 2; O = roman(t); O0 = roman(tr); X, Y = x / ARC, y / ARC
    u = LOS + X.mean() * EA + Y.mean() * ED; best = np.full(len(GRID), np.inf)
    for i, D in enumerate(GRID):
        r = O0 + D * u; R = np.linalg.norm(r); acc = -GM * r / R ** 3; vesc = np.sqrt(2 * GM / R)
        P = 0.5 * np.outer(dt ** 2, acc) - (O - O0)  # known part of the displacement
        for fr in VR:
            z = D + P @ LOS + fr * vesc * dt           # distance along the line of sight through the field centre
            # X*z = D*ux + P.EA + vx*dt + dx0
            bx, by = X * z - P @ EA, Y * z - P @ ED; ww = w * (D / z) ** 2
            S, St, Stt = ww.sum(), (ww * dt).sum(), (ww * dt * dt).sum(); den = S * Stt - St ** 2
            v = np.array([(S * (ww * b * dt).sum() - St * (ww * b).sum()) / den for b in (bx, by)])
            vt = np.sqrt(max(vesc ** 2 * (1 - fr ** 2), 0)); n = np.hypot(*v); v = v * vt / n if n > vt else v
            c0 = [((ww * b).sum() - q * St) / S for b, q in zip((bx, by), v)]
            c = sum((ww * (b - k - q * dt) ** 2).sum() for b, k, q in zip((bx, by), c0, v)) * (ARC / D) ** 2
            best[i] = min(best[i], c)
    return best


def distance_range(t, x, y, s, delta=9.0):
    """distances with chi2 within `delta` of the lowest, scaled up when the best fit has chi2/dof above 1 (about 3 sigma)"""
    c = chi2_curve(t, x, y, s); k = max(1.0, c.min() / max(2 * len(t) - 6, 1)); ok = c <= c.min() + delta * k
    return dict(best=round(float(GRID[c.argmin()]), 2), lo=round(float(GRID[ok].min()), 2), hi=round(float(GRID[ok].max()), 2), chi2=round(float(c.min()), 1),
                chi2_below_8=round(float(c[GRID < 8].min()), 1), chi2_above_8=round(float(c[GRID >= 8].min()), 1), scale=round(float(k), 2))


if __name__ == "__main__":
    Z = np.load(sys.argv[1]); t, x, y = Z["t"], Z["x"], Z["y"]; s = np.hypot(np.hypot(Z["ra_psf_err"], Z["dec_psf_err"]) / np.sqrt(2), 0.009)
    res = json.load(open(sys.argv[2])); sel = [r for r in res if len(r["epochs"]) >= 2 and r["n"] >= 5]
    for r in sel:
        i = np.array(r["rows"]); r["free"] = distance_range(t[i], x[i], y[i], s[i])
    json.dump(sel, open(sys.argv[3], "w"))
    A = [r for r in sel if r["n"] >= 6 and len(r["epochs"]) >= 3 and r["chi2"] / r["dof"] < 4.5]; B = [r for r in sel if len(r["epochs"]) == 2]
    print("accepted", len(A), "| best free distance below 8 au:", sum(r["free"]["best"] < 8 for r in A), "| range reaches below 8 au:", sum(r["free"]["lo"] < 8 for r in A), "| below 6 au:", sum(r["free"]["lo"] < 6 for r in A))
    for r in sorted(A, key=lambda r: r["free"]["lo"])[:12]: print("  n", r["n"], "epochs", r["epochs"], "linker D", r["dist"], "free", r["free"])
    print("2-epoch chains with 5+ detections", len(B), "| range reaches below 6 au:", sum(r["free"]["lo"] < 6 for r in B))
    for r in B[:20]: print("  n", r["n"], "rate", r["rate"], "D", r["dist"], "free", r["free"])
