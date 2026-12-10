"""Checks on the white-dwarf reading and on what Roman adds (advisor review). For each caldir:
A. Parallax zero-point vs colour from Gaia stars (G 19-21, RUWE < 1.4): median (ours - Gaia) per VIS-J bin. Tells whether
   the -1.9 mas offset of non-selected blue point sources also applies to blue STARS.
B. Envelope of non-degenerate stars in H_VIS vs VIS-J: Gaia stars with Gaia parallax/error > 5 and M_G < 10 (not WDs) in
   our photometry; H_VIS computed from Gaia PM. Prints per colour bin the max H_VIS of these (the faintest-RPM normal stars)
   and the movers' H_VIS (our PM) for comparison.
C. Euclid-only significance of the selected movers: count passing |PM_E|/sigma_eff,E >= 5 (Euclid alone).
Usage: python -I eu_checks.py <caldir> [<caldir> ...]"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eu_std2 import load, calib, rule, targets
mad = lambda v: 1.4826 * np.median(np.abs(np.asarray(v) - np.median(v))) if len(v) else np.nan
GA, MV, SE = [], [], []
for cd in sys.argv[1:]:
    F = load(cd); k, fl, _ = calib(cd, F); F["sel"], F["seff"], F["seffe"] = rule(F, k, fl)
    M = pd.read_csv(os.path.join(cd, "gaia_compare.csv")).merge(F[["rid", "cid", "plx", "splx", "mvis", "mj"]], on=["rid", "cid"], suffixes=("_g", ""))
    M["vj"] = M.mvis - M.mj; GA.append(M)
    S = F[targets(F) & F.sel].copy(); S["vj"] = S.mvis - S.mj; MV.append(S)
    SE.append(dict(tile=cd, n=len(S), euclid_only_5sig=int((S.pe5 / S.seffe >= 5).sum()), euclid_only_3sig=int((S.pe5 / S.seffe >= 3).sum())))
G = pd.concat(GA); S = pd.concat(MV)
print("A. parallax (ours - Gaia), Gaia stars G 19-21, RUWE < 1.4, by VIS-J:")
g = G[(G.ruwe < 1.4) & (G.phot_g_mean_mag >= 19) & (G.phot_g_mean_mag < 21)]
for lo, hi in ((-1, 0.5), (0.5, 0.8), (0.8, 1.0), (1.0, 1.5), (1.5, 2.0), (2.0, 4.0)):
    s = g[(g.vj >= lo) & (g.vj < hi)]; d = s.plx - s.parallax
    print(f"   VIS-J {lo:+.1f} to {hi:+.1f}: n {len(s):4d}  median {np.median(d) if len(s) else np.nan:+.2f}  error of median {1.2533 * mad(d) / np.sqrt(max(len(s), 1)):.2f} mas")
print("B. H_VIS envelope of non-degenerate Gaia stars (parallax/error > 5, M_G < 10) vs movers, by VIS-J:")
n = G[(G.parallax / G.parallax_error > 5) & (G.phot_g_mean_mag + 5 * np.log10(G.parallax / 100) < 10)].copy()
n["H"] = n.mvis + 5 * np.log10(np.hypot(n.pmra, n.pmdec) / 1000) + 5
S["H"] = S.mvis + 5 * np.log10(S.p5 / 1000) + 5
for lo, hi in ((-1, 0.0), (0.0, 0.5), (0.5, 1.0), (1.0, 1.5), (1.5, 2.0), (2.0, 3.0)):
    a = n[(n.vj >= lo) & (n.vj < hi)]; b = S[(S.vj >= lo) & (S.vj < hi)]
    print(f"   VIS-J {lo:+.1f} to {hi:+.1f}: Gaia normal stars n {len(a):3d}  H_VIS max {a.H.max() if len(a) else np.nan:5.2f} (p95 {np.nanpercentile(a.H, 95) if len(a) else np.nan:5.2f})"
          f"   movers n {len(b):3d}  H_VIS range {b.H.min() if len(b) else np.nan:5.2f}-{b.H.max() if len(b) else np.nan:5.2f}")
print("C. Euclid-only significance of selected movers:"); print(pd.DataFrame(SE).to_string(index=False))
# D. colour-dependent parallax zero-point: linear fit of (ours - Gaia) vs VIS-J over -1 < VIS-J < 1.2 (Gaia G 19-21),
#    applied per object; stacks for blue movers (VIS-J < 0.5, selected, no-Gaia-PM not required) and the blue control.
gg = g[(g.vj > -1) & (g.vj < 1.2)]; d = (gg.plx - gg.parallax).values; x = gg.vj.values
for _ in range(3):
    c = np.polyfit(x, d, 1); r = d - np.polyval(c, x); keep = np.abs(r) < 3 * mad(r); x, d = x[keep], d[keep]
print(f"D. parallax zero-point(VIS-J) = {c[1]:+.2f} {c[0]:+.2f} x (VIS-J)  [Gaia stars n {len(x)}]")
kp = mad(r[keep]) / np.median(gg.splx)  # rough: empirical scatter / formal (for reporting only)
rows = []
for cd in sys.argv[1:]:
    F = load(cd); k, fl, _ = calib(cd, F); F["sel"], F["seff"], _ = rule(F, k, fl)
    M = pd.read_csv(os.path.join(cd, "gaia_compare.csv"))[["rid", "cid", "parallax", "parallax_error", "phot_g_mean_mag", "ruwe"]].merge(F[["rid", "cid", "plx", "splx"]], on=["rid", "cid"])
    M = M[(M.ruwe < 1.4) & (M.phot_g_mean_mag >= 18) & (M.phot_g_mean_mag < 21)]
    kpt = mad((M.plx - M.parallax - np.median(M.plx - M.parallax)) / np.hypot(M.splx, M.parallax_error))
    F["vj"] = F.mvis - F.mj; F["plx_cc"] = F.plx - np.polyval(c, F.vj.clip(-1, 1.2)); F["se"] = kpt * F.splx
    T = targets(F) & np.isfinite(F.vj) & (F.mvis >= 21) & (F.mvis < 25.5) & (F.vj < 0.5)
    rows.append(F[T].assign(tile=cd))
B = pd.concat(rows)
def stack(s, lab):
    w = 1 / s.se ** 2; m = np.sum(w * s.plx_cc) / np.sum(w); e = 1 / np.sqrt(np.sum(w))
    print(f"   {lab:40s} n {len(s):4d}  colour-corrected weighted mean parallax {m:+.2f} +- {e:.2f} mas")
stack(B[B.sel], "selected blue movers (both tiles)"); stack(B[~B.sel], "non-selected blue targets (control)")
