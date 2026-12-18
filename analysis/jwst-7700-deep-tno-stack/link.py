"""Step 5 of the pre-registration: link one track per epoch with a five-parameter orbit.

Model (Bernstein & Khushalani form, zero radial velocity): a body at distance d from the field's observer at the mean time, with
constant transverse velocity plus solar acceleration. Parameters: RA*, Dec offsets, two transverse velocities, g = 1/d.
Used linearised in the tangent plane: theta(t) = theta0 + (w - g * obs_perp(t)) * ..., iterated once for the solar acceleration.

usage: link.py <proc_dir> <cal_file_for_wcs> <det> <tag+null> [offset_seed]   writes <det><tag>_links[_off].json
With offset_seed, epoch 2 tracks are displaced by 5-20 arcsec in a random direction (Null 3).
"""
import json
import sys
import warnings

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from make_inject import GM, observer, unit  # noqa: E402
import jwst_ephem  # noqa: E402

warnings.filterwarnings("ignore")
AS = 206264.806
OBS = observer                                           # replaced by the header ephemeris for real-sky data (use_headers)
RMS_MAX, RATE_SIG, RATE_FLOOR = 0.10, 3.0, 0.01          # arcsec, sigma, arcsec/h
G_GRID = 1 / np.array([25., 30., 35., 40., 45., 50., 60., 80., 120., 300.])


def use_headers(proc, tag=""):
    """Real-sky links use the header ephemeris; injected objects were generated with the old observer model, so their links keep it."""
    global OBS
    OBS = observer if "_inj" in tag else jwst_ephem.observer(f"{proc}/jwst_ephem.json")[0]


def frame(ra0, de0):
    n = unit(ra0, de0); e = np.array([-np.sin(np.radians(ra0)), np.cos(np.radians(ra0)), 0.0]); return n, e, np.cross(n, e)


class Orbit:
    """Design of the linear problem at fixed times: theta = a + b*t - g*O(t) - 0.5*g*GM*(S/R^3) t^2 (arcsec)."""

    def __init__(self, t, tm, ra0, de0):
        self.n, self.e, self.q = frame(ra0, de0)
        self.Om = OBS(tm)
        self.t = np.asarray(t) - tm
        O = np.array([OBS(x) for x in np.atleast_1d(t)]) - self.Om
        self.ox, self.oy, self.oz = O @ self.e, O @ self.q, O @ self.n

    def design(self, g):
        r = self.Om + self.n / g; R3 = np.linalg.norm(r) ** 3
        ax, ay = -GM * (r @ self.e) / R3, -GM * (r @ self.q) / R3
        dz = 1 - g * self.oz                                     # distance change by the observer's motion along the sight line
        return dz, (0.5 * ax * self.t ** 2 - self.ox) * g * AS, (0.5 * ay * self.t ** 2 - self.oy) * g * AS


def main():
    proc, cal, det, tag = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
    off = int(sys.argv[5]) if len(sys.argv) > 5 else None; use_headers(proc, tag)
    d = json.load(open(f"{proc}/{det}{tag}_tracks.json")); pad = json.load(open(f"{proc}/{det}_meta.json"))["pad"]
    w = WCS(fits.getheader(cal, "SCI"), naxis=2)
    ra0, de0 = map(float, w.all_pix2world(1023.5, 1023.5, 0))
    n, e, q = frame(ra0, de0)
    Ji = np.linalg.inv(np.array(d["J"]))
    t = np.array([ep["t0"] for ep in d["epochs"]]); tm = t.mean()
    T = []
    for k, ep in enumerate(d["epochs"]):
        tr = ep["tracks"]
        x, y = np.array([[r["x"] - pad, r["y"] - pad] for r in tr]).reshape(-1, 2).T
        a, b = w.all_pix2world(x, y, 0)
        u = np.array([unit(i, j) for i, j in zip(a, b)]).reshape(-1, 3)
        X, Y = (u @ e) / (u @ n) * AS, (u @ q) / (u @ n) * AS
        if off is not None and k == 1:
            rng = np.random.default_rng(off); rr, an = rng.uniform(5, 20), rng.uniform(0, 2 * np.pi); X, Y = X + rr * np.cos(an), Y + rr * np.sin(an)
        V = np.array([Ji @ (r["vx"], r["vy"]) for r in tr]).reshape(-1, 2)
        C = np.array([Ji @ np.array(r["cov"]).reshape(4, 4)[2:, 2:] @ Ji.T for r in tr]).reshape(-1, 2, 2)
        T.append(dict(X=X, Y=Y, V=V, C=C + np.eye(2) * RATE_FLOOR ** 2, sn=np.array([r["sn"] for r in tr]), fl=np.array([r["flux"] for r in tr]), tr=tr, ra=a, dec=b))
    orb = Orbit(t, tm, ra0, de0); eps = 0.02
    orb2 = Orbit(t + eps, tm, ra0, de0)
    best = {}
    if min(len(x["tr"]) for x in T) == 0:
        raise SystemExit("an epoch has no tracks")
    I0, I1, I2 = (np.linalg.inv(x["C"]) for x in T)
    for g in G_GRID:
        dz, px, py = orb.design(g); dz2, px2, py2 = orb2.design(g)
        # theta*dz = a + b*t + p  -> remove the parallax, leaving straight-line motion
        L = [(T[k]["X"] * dz[k] - px[k], T[k]["Y"] * dz[k] - py[k]) for k in range(3)]
        # rates with the parallax removed, arcsec/day
        dpx, dpy, ddz = (px2 - px) / eps, (py2 - py) / eps, (dz2 - dz) / eps
        R = [((T[k]["V"][:, 0] * 24 * dz[k] + T[k]["X"] * ddz[k] - dpx[k]), (T[k]["V"][:, 1] * 24 * dz[k] + T[k]["Y"] * ddz[k] - dpy[k])) for k in range(3)]
        vmax = np.sqrt(2 * GM * g) * g * AS * 1.05               # bound: transverse speed below escape (arcsec/day)
        f = (t[1] - t[0]) / (t[2] - t[0])
        if not len(L[0][0]) or not len(L[1][0]) or not len(L[2][0]):
            continue
        for i in range(len(L[0][0])):
            bx, by = (L[2][0] - L[0][0][i]) / (t[2] - t[0]), (L[2][1] - L[0][1][i]) / (t[2] - t[0])
            B = np.stack([bx, by], 1)
            d0, d2 = (np.array([R[0][0][i], R[0][1][i]]) - B) / 24, (np.stack(R[2], 1) - B) / 24
            q0, q2 = np.einsum("ij,jk,ik->i", d0, I0[i], d0), np.einsum("ij,ijk,ik->i", d2, I2, d2)
            for j in np.nonzero((np.hypot(bx, by) < vmax) & (q0 < 25) & (q2 < 25))[0]:
                # epoch 2 position predicted from 1 and 3; grid spacing in 1/d leaves a residual that the refit removes
                mx, my = L[0][0][i] + bx[j] * (t[1] - t[0]), L[0][1][i] + by[j] * (t[1] - t[0])
                for k in np.nonzero(np.hypot(L[1][0] - mx, L[1][1] - my) < 0.6)[0]:
                    dv = np.array([R[1][0][k] - bx[j], R[1][1][k] - by[j]]) / 24
                    if dv @ I1[k] @ dv <= 25:
                        best[(i, int(k), int(j))] = 1
    links = []
    gg = np.linspace(1 / 1000, 1 / 24, 240)
    des = [(orb.design(g), orb2.design(g)) for g in gg]
    for (i, k, j) in best:
        idx = (i, k, j); bestc = None
        for g, ((dz, px, py), (dz2, px2, py2)) in zip(gg, des):
            X = np.array([T[ep]["X"][m] for ep, m in enumerate(idx)]) * dz - px
            Y = np.array([T[ep]["Y"][m] for ep, m in enumerate(idx)]) * dz - py
            A = np.vstack([np.ones(3), t - tm]).T
            cx, rx = np.linalg.lstsq(A, X, rcond=None)[:2]; cy, ry = np.linalg.lstsq(A, Y, rcond=None)[:2]
            if np.hypot(cx[1], cy[1]) > np.sqrt(2 * GM * g) * g * AS:
                continue
            res = (X - A @ cx, Y - A @ cy); ss = (res[0] ** 2 + res[1] ** 2).sum()
            chi_r = []
            for ep, m in enumerate(idx):
                mv = np.array([(cx[1] + (px2[ep] - px[ep]) / eps - T[ep]["X"][m] * (dz2[ep] - dz[ep]) / eps) / dz[ep],
                               (cy[1] + (py2[ep] - py[ep]) / eps - T[ep]["Y"][m] * (dz2[ep] - dz[ep]) / eps) / dz[ep]]) / 24
                dv = T[ep]["V"][m] - mv; chi_r.append(float(dv @ np.linalg.solve(T[ep]["C"][m], dv)))
            c2 = ss / 0.01 ** 2 + sum(chi_r)
            if bestc is None or c2 < bestc[0]:
                bestc = (c2, g, float(np.sqrt(ss / 3)), chi_r, cx, cy)
        # 3 sigma for two degrees of freedom: chi2 < 11.83
        if bestc and bestc[2] < RMS_MAX and max(bestc[3]) < 11.83:
            sn = [float(T[ep]["sn"][m]) for ep, m in enumerate(idx)]; fl = [float(T[ep]["fl"][m]) for ep, m in enumerate(idx)]
            mag = [float(MZ - 2.5 * np.log10(f)) for f in fl]
            links.append(dict(idx=[int(v) for v in idx], dist=1 / bestc[1], rms=bestc[2], chi2rate=bestc[3], sn=sn, joint=float(np.sqrt(np.sum(np.square(sn)))), mag=mag,
                              dmag=max(mag) - min(mag), ra=[float(T[ep]["ra"][m]) for ep, m in enumerate(idx)], dec=[float(T[ep]["dec"][m]) for ep, m in enumerate(idx)],
                              a=[float(v) for v in bestc[4]], b=[float(v) for v in bestc[5]], t=t.tolist(), tm=float(tm), ra0=ra0, de0=de0))
    links.sort(key=lambda r: -r["joint"])
    good = [r for r in links if r["joint"] >= 10 and r["dmag"] < 0.75]
    name = f"{proc}/{det}{tag}_links{'' if off is None else '_off%d' % off}.json"
    json.dump(links, open(name, "w"))
    if off is None:
        print(det + tag, "tracks", [len(x["tr"]) for x in T], "links", len(links), "joint>=10 and dmag<0.75:", len(good))
        for r in links[:8]:
            print("  joint", round(r["joint"], 1), "S/N", np.round(r["sn"], 1).tolist(), "mag", np.round(r["mag"], 2).tolist(), "d", round(r["dist"], 1), "rms", round(r["rms"], 4), "chi2rate", np.round(r["chi2rate"], 1).tolist())
    return len(links), len(good)


if __name__ == "__main__":
    MZ = json.load(open(f"{sys.argv[1]}/{sys.argv[3]}_meta.json"))["zp"]
    main()
