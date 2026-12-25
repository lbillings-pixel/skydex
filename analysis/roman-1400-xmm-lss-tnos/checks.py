"""Per chain: tier (accept.py), set (development / search), catalogued body (rule of the A1 correction), leave-one-epoch-out.
Per catalogued body: exposures that cover its predicted place, and the nearest chain.
usage: checks.py <table.npz> <free.json> <known dir> <out.json>"""
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

sys.path.insert(0, str(Path(__file__).resolve().parent))
from accept import tier  # noqa: E402
from link import ARC, DE0, DIST, RA0, Linker  # noqa: E402
from load import tan  # noqa: E402
from plant import inside, tan_poly  # noqa: E402

Z = np.load(sys.argv[1]); T = {k: Z[k] for k in ("x", "y", "t", "ep", "img", "psf_flux", "psf_flux_err", "ra_psf_err", "dec_psf_err")}
X = json.load(open(sys.argv[1].replace(".npz", "_exp.json"))); S = json.load(open(sys.argv[2]))
s0 = np.hypot(T["ra_psf_err"], T["dec_psf_err"]) / np.sqrt(2)
L = Linker(T["t"], T["x"], T["y"], s0, T["psf_flux"], T["psf_flux_err"], T["img"], T["ep"], np.array([e["t"] for e in X]))
s = L.s


def sky(x, y):
    a, d = np.radians(RA0), np.radians(DE0); X_, Y_ = x / ARC, y / ARC; q = np.cos(d) - Y_ * np.sin(d)
    return (np.degrees(a + np.arctan2(X_, q)), np.degrees(np.arctan2(np.sin(d) + Y_ * np.cos(d), np.hypot(X_, q))))


def sexa(h, sep=" "):
    sg = -1 if "-" in h else 1; v = [float(q) for q in h.replace("-", "").replace("+", "").replace("'", " ").replace('"', "").replace(":", " ").split()]
    return sg * (v[0] + v[1] / 60 + v[2] / 3600)


def loo(i, e):
    """miss of epoch e predicted from the others: smallest chi2 per axis over distances allowed by the others"""
    a, b = i[T["ep"][i] != e], i[T["ep"][i] == e]
    if len(np.unique(T["ep"][a])) < 2 or len(a) < 4:
        return None
    best = 1e9
    t, w = L.t[a], 1 / s[a] ** 2; F = np.c_[np.ones(len(a)), t]; C = np.linalg.inv(F.T @ (w[:, None] * F)); fits = []
    for k, D in enumerate(DIST):
        g = ARC / D; c = 0; m = np.zeros((len(b), 2))
        for ax, (p, o) in enumerate(((T["x"], L.ox), (T["y"], L.oy))):
            q = C @ (F.T @ (w * (p[a] + g * o[a]))); c += (w * (p[a] + g * o[a] - F @ q) ** 2).sum(); m[:, ax] = p[b] + g * o[b] - q[0] - q[1] * L.t[b]
        fits.append((c, m))
    c0 = min(f[0] for f in fits); G = np.c_[np.ones(len(b)), L.t[b]]; V = G @ C @ G.T + np.diag(s[b] ** 2); Vi = np.linalg.inv(V)
    scale = max(1.0, c0 / max(2 * len(a) - 5, 1))
    for c, m in fits:
        if c < c0 + 9 * scale:
            best = min(best, sum(m[:, q] @ Vi @ m[:, q] for q in (0, 1)) / (2 * len(b)) / scale)
    return round(float(np.sqrt(best)), 2)


files = sorted(Path(sys.argv[3]).glob("known_distant_*.json")); K = {}
for f in files:
    for r in json.load(open(f))["data_second_pass"]:
        x, y = tan(np.array([15 * sexa(r[1])]), np.array([sexa(r[2])])); K.setdefault(r[0], []).append((float(f.stem.split("_")[2]) - 61397.0, x[0], y[0], float(r[6])))
K = {n: (CubicSpline([v[0] for v in V], [v[1:3] for v in V]), V[0][3]) for n, V in K.items() if len(V) >= 4}
ob = tan(np.array([15 * (2 + 25 / 60 + 40.9 / 3600)]), np.array([-(4 + 46 / 60 + 43 / 3600 + 0.0)]))  # J022540.9-044643, pass 61
out = []
for r in S:
    i = np.array(r["rows"]); nep = len(r["epochs"]); r["tier"] = tier(r["n"], nep, r["chi2"] / r["dof"], r["free"]["lo"])
    if nep < 3 or r["tier"] == "rejected":
        continue
    tm = T["t"][i].mean(); ra, de = sky(T["x"][i], T["y"][i]); r["ra"], r["dec"] = float(ra.mean()), float(de.mean()); r["set"] = "development" if r["ra"] >= 36.60 else "search"
    p = np.polyfit(T["t"][i] - tm, np.c_[T["x"][i], T["y"][i]], 1)[0] / 24; r["vx"], r["vy"], r["tm"] = float(p[0]), float(p[1]), float(tm)
    r["loo"] = {int(e): loo(i, e) for e in r["epochs"]}; r["known"] = None
    for n, (c, V) in K.items():
        d = np.hypot(*(np.c_[T["x"][i], T["y"][i]] - c(T["t"][i])).T); vk = c(tm, 1) / 24
        if d.max() < 30 and abs(p - vk).max() < 0.1:
            r["known"] = n
        r["sep"] = min(r.get("sep", (1e9, "")), (float(np.median(d)), n))
    j = i[T["ep"][i] == 0]
    if len(j) and np.hypot(T["x"][j] - ob[0], T["y"][j] - ob[1]).min() < 30:
        r["known"] = "J022540.9-044643"
    out.append(r)
print("tiers by set", dict(Counter((r["set"], r["tier"]) for r in out)))
print("accepted search set: by epochs", dict(Counter(len(r["epochs"]) for r in out if r["set"] == "search" and r["tier"] == "accepted")))
bad = [r for r in out if r["tier"] == "accepted" and any(v is not None and v > 3 for v in r["loo"].values())]
print("accepted with an epoch missed by more than 3 sigma when left out:", len(bad)); [print("  ", r["set"], r["n"], r["epochs"], r["loo"], "chi2/dof", round(r["chi2"] / r["dof"], 2)) for r in bad]
P = [tan_poly(e) for e in X]
for n, (c, V) in K.items():
    cov = Counter()
    for e, q in zip(X, P):
        p = c(e["t"])
        if inside(q, p[:1], p[1:]).any(): cov[e["epoch"]] += 1
    p = c(1.2); z = sorted((float(np.hypot(*(np.array([r["x"], r["y"]]) - c(r["tm"])))), r["tier"], round(r["vx"], 2), round(r["vy"], 2), r["n"]) for r in out)[:2]
    print(n, "V", V, "RA Dec %.4f %.4f" % sky(*p), "rate", np.round(c(1.2, 1) / 24, 2), "exposures by epoch", dict(cov), "identified" if any(r["known"] == n for r in out) else "NOT identified", "nearest chains (arcsec)", z)
print("J022540.9-044643:", [(r["tier"], r["n"], r["epochs"], round(np.hypot(r["vx"], r["vy"]), 2), r["free"]) for r in out if r["known"] == "J022540.9-044643"])
json.dump(out, open(sys.argv[4], "w"))
