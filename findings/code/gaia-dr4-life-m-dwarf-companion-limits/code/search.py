"""Project A search core (pre-registered; see docs/prereg.md).

analyse(source_id, epoch_csv, G, m_wd, plx, s_G, rng_seed) -> dict of arrays for columns
  [0] real data, [1..NSIM] null simulations, [NSIM+1..] injections.
Statistics per column: chi2_5 (single star), chi2_curv (+ acceleration and jerk: 4 extra), chi2_orb (best Keplerian,
grid), best P; plus rescaled versions where sigma is inflated so that the best model has chi2/nu = 1 when > 1.
"""
import os
import sys

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
import numpy as np  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dr4epoch as de  # noqa: E402

NSIM, NINJ = 200, 300
PGRID = np.exp(np.linspace(np.log(30), np.log(3000), 500))
EGRID = (0.0, 0.35, 0.7)
NPH = 6
ZMAX = 5.0
G_NEWTON_AU3_PER_MSUN_YR2 = 4 * np.pi ** 2
MJ_PER_MSUN = 1047.57


def design_curv(d):
    s, c = np.sin(d.theta.values), np.cos(d.theta.values)
    dt = d.dt.values
    return np.column_stack([de.design5(d), 0.5 * dt ** 2 * s, 0.5 * dt ** 2 * c, dt ** 3 / 6 * s, dt ** 3 / 6 * c])


def chi2_many(A, Y, W):
    N = A.T @ (A * W[:, None])
    B = A.T @ (Y * W[:, None])
    sol = np.linalg.solve(N, B)
    return np.sum(Y ** 2 * W[:, None], 0) - np.sum(B * sol, 0)


def orbit_search(d, Y, W):
    best = np.full(Y.shape[1], np.inf)
    bestP = np.zeros(Y.shape[1])
    for P in PGRID:
        for e in EGRID:
            for ph in range(NPH):
                c = chi2_many(de.design_orbit(d, P, e, ph / NPH * P / 365.25), Y, W)
                b = c < best
                best[b] = c[b]
                bestP[b] = P
    return best, bestP


def signal(d, a0, P, e, inc, Om, w, tp):
    A, B, F, G = de.campbell_to_thiele_innes(a0, inc, Om, w)
    X, Yy = de.xy(d.dt.values, P, e, tp)
    s, c = np.sin(d.theta.values), np.cos(d.theta.values)
    return c * (A * X + F * Yy) + s * (B * X + G * Yy)


def prepare(epoch_csv, s_G):
    """Transits, noise model, one-outlier rejection against the single-star fit. Returns (d, sig, n_dropped)."""
    d = de.read_transits(epoch_csv)
    if len(d) < 20:
        return d, None, 0
    sig = np.sqrt(d.err.values ** 2 + s_G ** 2)
    d2, keep = de.drop_worst_transit(d, de.design5(d), sig, zmax=ZMAX)
    sig = np.sqrt(d2.err.values ** 2 + s_G ** 2)
    return d2, sig, int((~keep).sum())


def analyse(epoch_csv, s_G, m_wd, plx, seed):
    rng = np.random.default_rng(seed)
    d, sig, ndrop = prepare(epoch_csv, s_G)
    if sig is None:
        return dict(n_transit=len(d), ok=False)
    n = len(d)
    W = 1 / sig ** 2
    A5 = de.design5(d)
    p5 = de.wls(A5, d.w.values, sig)[0]
    base = A5 @ p5
    Ynull = base[:, None] + rng.normal(size=(n, NSIM)) * sig[:, None]
    # injections: physical planets around this WD (dark companion: photocentre = WD)
    mp = np.exp(rng.uniform(np.log(0.5), np.log(80), NINJ))  # M_J
    a = np.exp(rng.uniform(np.log(0.3), np.log(15), NINJ))  # AU
    e = rng.uniform(0, 0.6, NINJ)
    inc = np.rad2deg(np.arccos(rng.uniform(-1, 1, NINJ)))
    Om = rng.uniform(0, 180, NINJ)
    w = rng.uniform(0, 360, NINJ)
    mtot = m_wd + mp / MJ_PER_MSUN
    P_d = np.sqrt(a ** 3 / mtot) * 365.25
    tp = rng.uniform(0, 1, NINJ) * P_d / 365.25
    a0 = a * (mp / MJ_PER_MSUN) / mtot * plx  # mas
    Yinj = np.column_stack([d.w.values + signal(d, *x) for x in zip(a0, P_d, e, inc, Om, w, tp)])
    Y = np.column_stack([d.w.values, Ynull, Yinj])
    c5 = chi2_many(A5, Y, W)
    cc = chi2_many(design_curv(d), Y, W)
    co, Pbest = orbit_search(d, Y, W)
    # rescaled statistics: inflate sigma so the better alternative model has chi2/nu = 1 (only if > 1)
    nu_o, nu_c = n - 12, n - 9
    f_o = np.maximum(co / nu_o, 1.0)
    f_c = np.maximum(cc / nu_c, 1.0)
    return dict(ok=True, n_transit=n, n_dropped=ndrop, sig_med=float(np.median(sig)),
                chi2_5=c5, dchi2_curv=c5 - cc, dchi2_orb=c5 - co, P_best=Pbest,
                dchi2_curv_rs=(c5 - cc) / f_c, dchi2_orb_rs=(c5 - co) / f_o,
                inj=dict(mp=mp, a=a, e=e, inc=inc, P_d=P_d, a0=a0))


def jitter_5par(epoch_csv):
    """Per-star excess noise making the 5-parameter fit chi2/nu = 1 (for the population noise model only)."""
    from scipy.optimize import brentq
    d = de.read_transits(epoch_csv)
    if len(d) < 20:
        return np.nan, len(d)
    A5 = de.design5(d)
    sig0 = d.err.values
    d2, keep = de.drop_worst_transit(d, A5, sig0 if (de.wls(A5, d.w.values, sig0)[3] / (len(d) - 5)) < 1 else
                                     np.sqrt(sig0 ** 2 + np.median(sig0) ** 2), zmax=ZMAX)
    A5 = de.design5(d2)
    f = lambda j: de.wls(A5, d2.w.values, np.sqrt(d2.err.values ** 2 + j ** 2))[3] / (len(d2) - 5) - 1
    return (0.0 if f(0) <= 0 else brentq(f, 0, 100)), len(d2)
