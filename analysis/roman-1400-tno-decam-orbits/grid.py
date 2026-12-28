"""Orbits allowed by the Roman positions, as a grid fine enough for a set of exposures.
allowed(): modes of the 3-sigma region ordered by their effect on the sky; step so that the worst exposure is off by less than TOL."""
import numpy as np
import orbit as o
TOL = 0.35
def modes(p, C, B, utc, obs, R):
    """columns M: parameter change per unit of each mode; amp: largest displacement (arcsec) of a 1-sigma change in any exposure"""
    L = np.linalg.cholesky(C); J = o.jac(p, B, utc, obs, R) @ L; U, S, Vt = np.linalg.svd(J.reshape(-1, 6), full_matrices=False); M = L @ Vt.T
    amp = np.sqrt(((J @ Vt.T) ** 2).sum(1)).max(0); return M, amp
def axis(nsig, amp, half):
    """centres of equal cells that cover -nsig..nsig, none wider than 2 x half on the sky; one cell sits at 0"""
    n = max(1, int(np.ceil(nsig * amp / half))); return nsig * ((2 * np.arange(n) + 1) / n - 1)
def allowed(p, C, B, utc, obs, R, nsig=3.0, tol=TOL, cap=None):
    """returns parameters of every tried orbit (n, 6), the steps, and the number per mode"""
    M, amp = modes(p, C, B, utc, obs, R); use = [k for k in range(6) if nsig * amp[k] > 0.25 * tol]; m = max(len(use), 1); half = tol / np.sqrt(m); ax = []
    for k in range(6):
        if k in use: ax.append(axis(nsig, amp[k], half))
        else: ax.append(np.zeros(1))
    num = [len(a) for a in ax]
    if cap and np.prod(num) > cap: return None, amp, num
    G = np.stack(np.meshgrid(*ax, indexing="ij"), -1).reshape(-1, 6); G = G[(G**2).sum(1) <= (nsig + 0.5) ** 2]; P = p + G @ M.T; ok = np.concatenate([o.energy(q, B, R) < 0 for q in np.array_split(P, max(1, len(P) // 200000))]); return P[ok], amp, num
