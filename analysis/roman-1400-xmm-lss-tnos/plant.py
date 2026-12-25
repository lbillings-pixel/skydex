"""Chance of detection from stationary point sources, and planted moving objects.
usage: plant.py detprob <table.npz> <near.npz> <out.json>
       plant.py plant <table.npz> <near.npz> <detprob.json> <out.json> <n> <seed>"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_search import select  # noqa: E402

ARC = 206264.80624709636
EDGE = np.array([0, 3, 4, 4.5, 5, 5.5, 6, 7, 8, 10, 13, 17, 25, 40, 80, 200])
COLOUR = np.array([0.0, -0.35, 0.0, -0.35, -0.3, -0.1])  # mag relative to F087, close to the development chains; only sets the relative depth


def tan_poly(e):
    from load import tan
    p = np.array(e["poly"]); return np.c_[tan(p[:, 0], p[:, 1])]


def inside(P, x, y):
    s = np.array([(P[(i + 1) % 4, 0] - P[i, 0]) * (y - P[i, 1]) - (P[(i + 1) % 4, 1] - P[i, 1]) * (x - P[i, 0]) for i in range(4)])
    return (s > 0).all(0) | (s < 0).all(0)


def main_detprob(tab, nearf, out):
    Z = np.load(tab); T = {k: Z[k] for k in Z.files}; X = json.load(open(tab.replace(".npz", "_exp.json")))
    near = np.load(nearf)["near"]; sn = T["psf_flux"] / T["psf_flux_err"]; xy = np.c_[T["x"], T["y"]]
    good = select(T, np.full(len(near), 9.0))            # shape cuts only
    epi = np.array([e["epoch"] for e in X]); polys = [tan_poly(e) for e in X]
    sig = np.array([np.median(T["psf_flux_err"][(T["img"] == i) & (sn < 10)]) if ((T["img"] == i) & (sn < 10)).any() else np.nan for i in range(len(X))])
    num, den = np.zeros((2, len(EDGE) - 1)), np.zeros((2, len(EDGE) - 1))
    for a, b, f in ((0, 2, 0), (2, 0, 0), (1, 3, 1), (3, 1, 1)):  # stars of epoch a (seen twice or more, point-like) looked for in b
        i = np.where((T["ep"] == a) & good & (T["psf_gof"] < 1.6) & (near < 0.05))[0]
        tr = cKDTree(xy[i]); g = tr.query_ball_point(xy[i], 0.04); n = np.array([len(v) for v in g])
        first = np.array([min(v) for v in g]) == np.arange(len(i)); keep = np.where(first & (n >= 2))[0]
        flux = np.array([T["psf_flux"][i[g[q]]].mean() for q in keep]); pos = np.array([xy[i[g[q]]].mean(0) for q in keep])
        for im in np.where(epi == b)[0]:
            P = polys[im]; c = P.mean(0); Q = c + (P - c) * 0.985
            m = np.where((abs(pos[:, 0] - c[0]) < 400) & (abs(pos[:, 1] - c[1]) < 400))[0]; m = m[inside(Q, pos[m, 0], pos[m, 1])]
            j = np.where((T["img"] == im) & good)[0]
            if len(m) == 0 or len(j) == 0:
                continue
            d, _ = cKDTree(xy[j]).query(pos[m], distance_upper_bound=0.08)
            k = np.clip(np.digitize(flux[m] / sig[im], EDGE) - 1, 0, len(EDGE) - 2)
            np.add.at(den[f], k, 1); np.add.at(num[f], k, np.isfinite(d))
    s = np.hypot(T["ra_psf_err"], T["dec_psf_err"]) / np.sqrt(2); u = good & (T["psf_gof"] < 1.6)
    spos = [float(np.median((s * sn)[u & (T["ep"] == e) & (sn > 5) & (sn < 30)])) for e in range(6)]
    r = dict(edge=EDGE.tolist(), p=(num / np.maximum(den, 1)).round(4).tolist(), n=den.astype(int).tolist(), sig=[None if np.isnan(v) else round(float(v), 4) for v in sig], spos_times_sn=spos)
    json.dump(r, open(out, "w"))
    for f in (0, 1): print(["F087", "F146"][f], [(float(EDGE[q]), round(num[f, q] / max(den[f, q], 1), 3), int(den[f, q])) for q in range(len(EDGE) - 1)])
    print("sigma per epoch (nJy)", [round(float(np.nanmedian(sig[epi == e])), 2) for e in range(6)], "pos err x S/N", np.round(spos, 3))


def orbits(n, rng, xr, yr, dr=(10, 150)):
    """positions and velocities near the field: transverse speed from orbits of eccentricity 0-0.5, inclination up to 60 deg"""
    from link import DE0, GM, RA0
    a, b = np.radians(RA0), np.radians(DE0)
    ea = np.array([-np.sin(a), np.cos(a), 0]); ed = np.array([-np.sin(b) * np.cos(a), -np.sin(b) * np.sin(a), np.cos(b)])
    los = np.array([np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)])
    d = np.exp(rng.uniform(np.log(dr[0]), np.log(dr[1]), n)); x, y = rng.uniform(*xr, n), rng.uniform(*yr, n)
    u = los + np.outer(x / ARC, ea) + np.outer(y / ARC, ed); u /= np.linalg.norm(u, axis=1)[:, None]
    return d, x, y, u, ea, ed, los


def main_plant(tab, nearf, dp, out, n, seed):
    from link import GM, MJD0, OBS, UTC2TDB
    from scipy.interpolate import CubicSpline
    rng = np.random.default_rng(seed)
    Z = np.load(tab); T = {k: Z[k] for k in Z.files}; X = json.load(open(tab.replace(".npz", "_exp.json"))); near = np.load(nearf)["near"]
    D = json.load(open(dp)); P = np.array(D["p"]); sig = np.array([np.nan if v is None else v for v in D["sig"]])
    d, x, y, u, ea, ed, los = orbits(n, rng, (T["x"].min() + 60, T["x"].max() - 60), (T["y"].min() + 60, T["y"].max() - 60))
    o = np.loadtxt(OBS, delimiter=",", skiprows=1); O = CubicSpline(o[:, 0] - 2400000.5 - MJD0, o[:, 1:4])
    r0 = O(1.2) + u * d[:, None]; R = np.linalg.norm(r0, axis=1); rh = r0 / R[:, None]
    e = rng.uniform(0, 0.5, n); q = R / (1 + e * rng.uniform(-1, 1, n)); sma = np.maximum(q, R / (1 + e) * 1.001)
    v = np.sqrt(GM * (2 / R - 1 / sma)); fr = rng.uniform(-1, 1, n) * np.minimum(e, 0.5); vt = v * np.sqrt(1 - fr ** 2)
    eps = np.radians(23.439291); pole = np.array([0, -np.sin(eps), np.cos(eps)])
    east = np.cross(pole, rh); east /= np.linalg.norm(east, axis=1)[:, None]; nor = np.cross(rh, east)
    ang = rng.uniform(-np.radians(60), np.radians(60), n)
    V = (v * fr)[:, None] * rh + vt[:, None] * (np.cos(ang)[:, None] * east + np.sin(ang)[:, None] * nor)
    acc = -GM * rh / R[:, None] ** 2; mag = rng.uniform(22.5, 28, n); amp = np.abs(rng.normal(0, 0.1, n)); ph = rng.uniform(0, 6.3, n); per = rng.uniform(0.15, 0.8, n)
    new = {k: [] for k in ("x", "y", "t", "ep", "img", "psf_flux", "psf_flux_err", "ra_psf_err", "dec_psf_err", "obj")}; cover = np.zeros((n, 6), int)
    rate = np.zeros(n)
    trees = {k: cKDTree(np.c_[T["x"], T["y"]][T["ep"] != k]) for k in range(6)}
    for im, ex in enumerate(X):
        t = ex["t"]
        if np.isnan(sig[im]): continue
        def pos(tt):
            w = r0 + V * (tt - 1.2) + 0.5 * acc * (tt - 1.2) ** 2 - O(tt + UTC2TDB); w = w / (w @ los)[:, None]
            return w @ ea * ARC, w @ ed * ARC
        X1, Y1 = pos(t); Q = tan_poly(ex); c = Q.mean(0); inn = inside(c + (Q - c) * 0.985, X1, Y1)
        if not inn.any(): continue
        k = ex["epoch"]; i = np.where(inn)[0]; cover[i, k] += 1
        X2, Y2 = pos(t + ex["dt"] / 86400); trail = np.hypot(X2 - X1, Y2 - Y1)[i]; rate[i] = trail / ex["dt"] * 3600
        m = mag[i] + COLOUR[k] + amp[i] * np.sin(2 * np.pi * t / per[i] + ph[i])
        s0 = 0.055                                          # arcsec, Gaussian width of the PSF core
        loss = np.sqrt(s0 ** 2 / (s0 ** 2 + trail ** 2 / 12)) ** 0.5  # S/N loss of a point-source fit to a trail, second moments
        flux = 10 ** (0.4 * (31.4 - m)) * loss
        p = P[k % 2 if k < 4 else 0][np.clip(np.digitize(flux / sig[im], EDGE) - 1, 0, len(EDGE) - 2)]
        ferr = np.hypot(sig[im], 0.015 * flux); sp = D["spos_times_sn"][k] * ferr / flux
        ok = rng.uniform(size=len(i)) < p
        xx, yy = X1[i] + rng.normal(0, np.hypot(sp, 0.009)), Y1[i] + rng.normal(0, np.hypot(sp, 0.009))
        dn, _ = trees[k].query(np.c_[xx, yy], distance_upper_bound=0.15); ok &= ~np.isfinite(dn)
        j = i[ok]; new["obj"].append(j); new["x"].append(xx[ok]); new["y"].append(yy[ok]); new["t"].append(np.full(len(j), t)); new["ep"].append(np.full(len(j), k)); new["img"].append(np.full(len(j), im))
        new["psf_flux"].append(np.maximum(flux[ok] + rng.normal(0, ferr[ok]), 3 * ferr[ok])); new["psf_flux_err"].append(ferr[ok]); new["ra_psf_err"].append(sp[ok]); new["dec_psf_err"].append(sp[ok])
    new = {k: np.concatenate(v) for k, v in new.items()}
    from link import Linker
    k = select(T, near); C = {c: np.concatenate([T[c][k], new[c]]) for c in new if c != "obj"}; obj = np.concatenate([np.full(k.sum(), -1), new["obj"]])
    L = Linker(C["t"], C["x"], C["y"], np.hypot(C["ra_psf_err"], C["dec_psf_err"]) / np.sqrt(2), C["psf_flux"], C["psf_flux_err"], C["img"].astype(int), C["ep"], np.array([e["t"] for e in X]), 0.009)
    _, chains = L.run(); rec = np.zeros(n, int); nep = np.zeros(n, int); mixed = 0; dist = np.zeros(n); chi = np.full(n, np.nan)
    from link import DIST
    for ids, f in chains:
        a = obj[list(ids)]; b = np.bincount(a[a >= 0], minlength=1)
        if b.sum() == 0: continue
        w = b.argmax()
        if len(ids) >= 6 and len(np.unique(C["ep"][list(ids)])) >= 3:
            mixed += b[w] < len(ids); rec[w], nep[w], dist[w], chi[w] = len(ids), len(np.unique(C["ep"][list(ids)])), DIST[int(f[1])], f[0] / (2 * len(ids) - 5)
    ne = (cover >= 2).sum(1)
    json.dump(dict(mag=mag.tolist(), d=d.tolist(), cover=cover.tolist(), rec=rec.tolist(), nep=nep.tolist(), fit_d=dist.tolist(), chi2dof=chi.tolist(), rate=rate.tolist(), x=x.tolist(), y=y.tolist()), open(out, "w"))
    print("planted", n, "detections", len(new["x"]), "recovered (>=6 det, >=3 epochs)", int((rec > 0).sum()), "chains with a wrong member", int(mixed), "median chi2/dof", round(float(np.nanmedian(chi)), 2))
    for lo in np.arange(22.5, 28, 0.5):
        for nm, c in (("4+ epochs covered", ne >= 4), ("3+ covered", ne >= 3), ("all", ne >= 0)):
            z = c & (mag >= lo) & (mag < lo + 0.5) & (d > 10); print("F087 AB %.1f-%.1f" % (lo, lo + .5) if nm[0] == "4" else "   ", nm, int(z.sum()), "%.2f" % (rec[z] > 0).mean(), end="  ")
        print()
    z = (ne >= 4) & (mag >= 24) & (mag < 25); print("GATE AB 24-25, 4+ epochs with 2+ exposures: %.3f of %d" % ((rec[z] > 0).mean(), z.sum()))
    for a, b in ((10, 15), (15, 25), (25, 40), (40, 70), (70, 150)):
        q = z & (d >= a) & (d < b); w = q & (rec > 0); print("  distance", a, b, "%.2f of %d" % ((rec[q] > 0).mean(), q.sum()), "fit/true distance", np.round(np.percentile(dist[w] / d[w], [5, 50, 95]), 2) if w.any() else "")


if __name__ == "__main__":
    a = sys.argv
    main_detprob(*a[2:5]) if a[1] == "detprob" else main_plant(*a[2:6], int(a[6]), int(a[7]))
