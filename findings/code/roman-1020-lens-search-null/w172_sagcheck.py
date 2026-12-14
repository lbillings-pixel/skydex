"""w172 audit: does o3_vet.py's sagitta estimator recover the bow of an arc that IS a circle about the galaxy, for arcs like f1 and f3?
Synthetic noise-free arcs (Gaussian in radius, sigma 2.3 px = PSF 1.7 px + 1.5 px smoothing; Gaussian in azimuth), thresholded at the
same fraction of the peak as the real F062 masks (5 / 41 and 10 / 41 for f1; 5 / 34 and 10 / 34 for f3). Usage: python -I w172_sagcheck.py"""
import numpy as np
PIX = 0.055; n = 121; c = 60; yy, xx = np.mgrid[:n, :n]; rr = np.hypot(xx - c, yy - c) * PIX; ang = np.degrees(np.arctan2(yy - c, xx - c))
def sag(det, m):
    w = np.clip(det[m], 0, None); X = np.c_[xx[m] - c, yy[m] - c].astype(float); mu = np.average(X, axis=0, weights=w)
    ev, evec = np.linalg.eigh(np.cov((X - mu).T, aweights=w)); u = evec[:, 1]; v = np.array([-u[1], u[0]]); t = (X - mu) @ u; q = (X - mu) @ v
    bins = np.linspace(t.min(), t.max(), 9); tc, qc = [], []
    for lo, hi in zip(bins[:-1], bins[1:]):
        s_ = (t >= lo) & (t <= hi)
        if w[s_].sum() > 0: tc.append(np.average(t[s_], weights=w[s_])); qc.append(np.average(q[s_], weights=w[s_]))
    tc, qc = np.array(tc), np.array(qc); cf = np.polyfit(tc, qc, 2); L = tc.max() - tc.min(); Rm = np.hypot(*mu) * PIX
    return abs(cf[0]) * (L / 2) ** 2 * PIX, (L * PIX) ** 2 / (8 * Rm), L * PIX
for name, r0, real in (("f1-like", 0.83, "real F062: 0.127 vs 0.209 (S/N>5 mask, 101 deg), 0.064 vs 0.126 (S/N>10, 73 deg)"), ("f3-like", 0.59, "real F062: 0.085 vs 0.139 (97 deg), 0.048 vs 0.083 (74 deg)")):
    print(name, "|", real)
    for sphi in (20, 25, 30, 40):
        det = np.exp(-(rr - r0) ** 2 / (2 * (2.3 * PIX) ** 2)) * np.exp(-((ang - 20 + 180) % 360 - 180) ** 2 / (2 * sphi ** 2))
        for frac in (0.12, 0.24):
            m = det > frac; s, e, L = sag(det, m); a = (ang[m] - 20 + 180) % 360 - 180
            print(f"   azimuthal sigma {sphi} deg, threshold {frac:.2f} of peak: mask spans {np.ptp(a):.0f} deg, length {L:.2f}\"; estimator sagitta {s:.3f}\" vs its own expectation L^2/8R {e:.3f}\" -> ratio {s / e:.2f}")
