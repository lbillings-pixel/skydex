"""Reduced-proper-motion envelope of normal stars, with a colour-consistency cut. Reference = Gaia DR3 stars with
parallax/error > 5 and M_G < 10 measured in our photometry. Bright red stars can get a spurious blue VIS-J (saturated
NISP), so: (1) print G and BP-RP of the reference stars with VIS-J < 0.5; (2) fit VIS-J as a function of BP-RP on
unsaturated Gaia stars (VIS 19-21, RUWE < 1.4) and keep reference stars with VIS >= 18.5 and |VIS-J - fit| < 0.4;
(3) recompute the envelope (max H_VIS per VIS-J bin). Usage: python -I eu_envelope.py <caldir> [...]"""
import sys, os, numpy as np, pandas as pd
A = []
for cd in sys.argv[1:]:
    A.append(pd.read_csv(os.path.join(cd, "gaia_compare.csv")).assign(tile=cd))
G = pd.concat(A); G["vj"] = G.mvis - G.mj; G = G[np.isfinite(G.vj)]
G["H"] = G.mvis + 5 * np.log10(np.hypot(G.pmra, G.pmdec) / 1000) + 5; G["MG"] = G.phot_g_mean_mag + 5 * np.log10(G.parallax / 100)
cal = G[(G.mvis >= 19) & (G.mvis < 21) & (G.ruwe < 1.4) & np.isfinite(G.bp_rp) & (G.bp_rp > -0.5) & (G.bp_rp < 3.5)]
bins = np.arange(-0.5, 3.6, 0.25); cen, med = [], []
for lo in bins[:-1]:
    b = cal[(cal.bp_rp >= lo) & (cal.bp_rp < lo + 0.25)]
    if len(b) >= 5: cen.append(b.bp_rp.median()); med.append(b.vj.median())
f = lambda x: np.interp(x, cen, med)
print("VIS-J vs BP-RP (unsaturated Gaia stars, bin medians): " + ", ".join(f"{a:.2f}:{b:+.2f}" for a, b in zip(cen, med)))
R = G[(G.parallax / G.parallax_error > 5) & (G.MG < 10)].copy()
print(f"reference stars (parallax/error > 5, M_G < 10): {len(R)}")
blue = R[R.vj < 0.5].sort_values("H", ascending=False)
print(f"reference stars with VIS-J < 0.5: {len(blue)}; of these with BP-RP > 1.5 (red in Gaia): {int((blue.bp_rp > 1.5).sum())}; with VIS < 18.5: {int((blue.mvis < 18.5).sum())}")
print(blue[["phot_g_mean_mag", "bp_rp", "MG", "mvis", "vj", "H"]].head(12).round(2).to_string(index=False))
R["ok"] = (R.mvis >= 18.5) & np.isfinite(R.bp_rp) & (np.abs(R.vj - f(R.bp_rp)) < 0.4)
print(f"colour-consistent reference stars: {int(R.ok.sum())} of {len(R)}")
for lo, hi in ((-1, 0.0), (0.0, 0.5), (0.5, 1.0), (1.0, 1.5), (1.5, 2.0), (2.0, 3.0)):
    a = R[(R.vj >= lo) & (R.vj < hi)]; c = a[a.ok]
    print(f"   VIS-J {lo:+.1f} to {hi:+.1f}: all n {len(a):3d} H max {a.H.max() if len(a) else np.nan:5.2f} | colour-consistent n {len(c):3d} H max {c.H.max() if len(c) else np.nan:5.2f}"
          f" (BP-RP {c.bp_rp.min() if len(c) else np.nan:.2f}-{c.bp_rp.max() if len(c) else np.nan:.2f})")
R[R.ok][["vj", "H"]].to_csv(os.path.join(sys.argv[1], "envelope_ref.csv"), index=False)
