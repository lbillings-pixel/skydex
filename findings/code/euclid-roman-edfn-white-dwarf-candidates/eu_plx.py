"""Five-parameter astrometric fit (position, proper motion, parallax) for every Roman-Euclid pair in pm_objects.parquet,
and a Euclid-only five-parameter fit. Parallax factors from the Earth's barycentric position (astropy built-in ephemeris);
Euclid and Roman orbit L2 (1.01 AU), applied as a 1.01 scale. Field is ~2 deg from the ecliptic pole, so the parallax
ellipse is nearly a circle of radius plx.
Writes <caldir>/plx_objects.parquet (rid, cid, plx, splx, pm5x, pm5y, spm5x, spm5y, rchi5, and Euclid-only plxe, splxe,
pme5x, pme5y, spme5x, spme5y, rchie5, n_e). Usage: python -I eu_plx.py <caldir> <ra0> <dec0>"""
import sys, os, numpy as np, pandas as pd
from astropy.time import Time
from astropy.coordinates import get_body_barycentric

cd, RA0, DE0 = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
YR = 365.25
F = pd.read_parquet(os.path.join(cd, "pm_objects.parquet"), columns=["rid", "cid", "ex", "ey"])
E = pd.read_parquet(os.path.join(cd, "euc_det.parquet"), columns=["cid", "t", "xa", "ya", "sig"])
E = E[E.cid.isin(F.cid)]
RO = pd.read_parquet(os.path.join(cd, "rom_objects.parquet")).loc[F.rid]

def earth(mjd):
    p = get_body_barycentric("earth", Time(np.asarray(mjd, float), format="mjd", scale="tdb"))
    return np.c_[p.x.to_value("AU"), p.y.to_value("AU"), p.z.to_value("AU")] * 1.01
tu = np.unique(E.t.values); Pe = dict(zip(tu, earth(tu)))
Pr = dict(zip(RO.index, earth(RO.rt.values)))
d2r = np.pi / 180
def untan(x, y):
    xi, eta = np.radians(x / 3600), np.radians(y / 3600); a0, d0 = RA0 * d2r, DE0 * d2r
    den = np.cos(d0) - eta * np.sin(d0)
    return a0 + np.arctan2(xi, den), np.arctan2(np.sin(d0) + eta * np.cos(d0), np.hypot(xi, den))
F["a"], F["d"] = untan(F.ex.values, F.ey.values)

def pfac(P, a, d):
    X, Y, Z = P[:, 0], P[:, 1], P[:, 2]
    return X * np.sin(a) - Y * np.cos(a), X * np.cos(a) * np.sin(d) + Y * np.sin(a) * np.sin(d) - Z * np.cos(d)

def fit5(t, x, y, sx, sy, fx, fy):
    """Joint fit x = x0 + pmx t + plx fx, y = y0 + pmy t + plx fy. Units: arcsec, yr. Returns params, sigmas, chi2, dof."""
    n = len(t); t0 = np.average(t, weights=1 / sx ** 2); tt = t - t0
    A = np.zeros((2 * n, 5)); A[:n, 0] = 1; A[n:, 1] = 1; A[:n, 2] = tt; A[n:, 3] = tt; A[:n, 4] = fx; A[n:, 4] = fy
    b = np.r_[x, y]; w = 1 / np.r_[sx, sy] ** 2
    N = A.T @ (A * w[:, None])
    try: C = np.linalg.inv(N)
    except np.linalg.LinAlgError: return None
    p = C @ (A.T @ (w * b)); chi = float(np.sum(w * (b - A @ p) ** 2))
    return p, np.sqrt(np.diag(C)), chi, 2 * n - 5

Eg = dict(tuple(E.groupby("cid")))
rows = []
for r in F.itertuples():
    e = Eg.get(r.cid)
    if e is None or len(e) < 4: continue
    ro = RO.loc[r.rid]
    Pe_ = np.array([Pe[t] for t in e.t.values]); fxe, fye = pfac(Pe_, r.a, r.d)
    fxr, fyr = pfac(Pr[r.rid][None, :], r.a, r.d)
    rsx = np.sqrt((ro.rsx if np.isfinite(ro.rsx) else 0.03) ** 2 + 0.004 ** 2)
    rsy = np.sqrt((ro.rsy if np.isfinite(ro.rsy) else 0.03) ** 2 + 0.004 ** 2)
    t = np.r_[e.t.values, ro.rt] / YR
    o = fit5(t, np.r_[e.xa.values, ro.rx], np.r_[e.ya.values, ro.ry], np.r_[e.sig.values, rsx], np.r_[e.sig.values, rsy],
             np.r_[fxe, fxr], np.r_[fye, fyr])
    oe = fit5(e.t.values / YR, e.xa.values, e.ya.values, e.sig.values, e.sig.values, fxe, fye)
    if o is None or oe is None: continue
    (p, s, chi, dof), (pe, se, chie, dofe) = o, oe
    rows.append(dict(rid=r.rid, cid=r.cid, pm5x=p[2] * 1e3, pm5y=p[3] * 1e3, spm5x=s[2] * 1e3, spm5y=s[3] * 1e3, plx=p[4] * 1e3, splx=s[4] * 1e3,
                     rchi5=chi / dof, pme5x=pe[2] * 1e3, pme5y=pe[3] * 1e3, spme5x=se[2] * 1e3, spme5y=se[3] * 1e3,
                     plxe=pe[4] * 1e3, splxe=se[4] * 1e3, rchie5=chie / max(dofe, 1), n_e=len(e)))
O = pd.DataFrame(rows)
O.to_parquet(os.path.join(cd, "plx_objects.parquet"), index=False)
print(f"five-parameter fits: {len(O)}; median formal parallax error {O.splx.median():.2f} mas (Euclid-only {O.splxe.median():.2f})")
