"""Parallax scale check: our parallax minus a piecewise colour zero-point (Gaia stars G 19-21, RUWE < 1.4, binned in VIS-J,
interpolated through bin medians, flat outside) against Gaia DR3 parallax, for Gaia stars with VIS 18-21 (unsaturated),
RUWE < 1.4, Gaia parallax/error > 10, G >= 16 and >= 8 Euclid epochs (excludes saturated stars). Fits ours_corrected = s * gaia + c (weighted). Usage: python -I eu_plxscale.py <caldir> [...]"""
import sys, os, numpy as np, pandas as pd
A = []
for cd in sys.argv[1:]:
    G = pd.read_csv(os.path.join(cd, "gaia_compare.csv"))
    P = pd.read_parquet(os.path.join(cd, "plx_objects.parquet"))[["rid", "cid", "plx", "splx", "rchi5"]]
    A.append(G.merge(P, on=["rid", "cid"]).assign(tile=cd))
G = pd.concat(A); G["vj"] = G.mvis - G.mj; G = G[np.isfinite(G.plx) & np.isfinite(G.vj)]
z = G[(G.phot_g_mean_mag >= 19) & (G.phot_g_mean_mag < 21) & (G.ruwe < 1.4)]
edges = [-1, 0.5, 0.8, 1.0, 1.5, 2.0, 4.0]; cen, med = [], []
for lo, hi in zip(edges[:-1], edges[1:]):
    b = z[(z.vj >= lo) & (z.vj < hi)]; cen.append(np.median(b.vj)); med.append(np.median(b.plx - b.parallax))
zp = lambda v: np.interp(v, cen, med)
S = G[(G.mvis >= 18) & (G.mvis < 21) & (G.ruwe < 1.4) & (G.parallax / G.parallax_error > 10) & (G.rchi5 < 3) & (G.phot_g_mean_mag >= 16) & (G["ne"] >= 8)].copy()
S["pc"] = S.plx - zp(S.vj)
w = 1 / (S.splx ** 2 + S.parallax_error ** 2)
X = np.c_[S.parallax, np.ones(len(S))]; W = np.diag(w)
cov = np.linalg.inv(X.T @ W @ X); s, c = cov @ X.T @ W @ S.pc
r = (S.pc - (s * S.parallax + c)) * np.sqrt(w); infl = max(1.0, np.sqrt(np.sum(r ** 2) / (len(S) - 2)))
print(f"zero-point bins (VIS-J centre: median ours-Gaia): " + ", ".join(f"{a:+.2f}: {b:+.2f}" for a, b in zip(cen, med)))
print(f"stars n {len(S)} (Gaia parallax {S.parallax.min():.1f}-{S.parallax.max():.1f} mas, VIS-J {S.vj.min():+.1f}..{S.vj.max():+.1f})")
print(f"fit: ours_corrected = {s:.3f} (+- {np.sqrt(cov[0, 0]) * infl:.3f}) x Gaia {c:+.2f} (+- {np.sqrt(cov[1, 1]) * infl:.2f}) mas; chi2/dof inflation {infl:.2f}")
for lo, hi in ((1, 2), (2, 4), (4, 20)):
    b = S[(S.parallax >= lo) & (S.parallax < hi)]
    print(f"   Gaia parallax {lo}-{hi} mas: n {len(b):3d}  median Gaia {b.parallax.median():.2f}  median ours corrected {b.pc.median():+.2f}")
