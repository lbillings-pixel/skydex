"""Tests of the white-dwarf reading of blue movers (advisor review, POST-INSPECTION on tile 102158272).
Blue = Euclid VIS - J_E < 0.5 (AB). Targets/rule/calibration as eu_std2.py.
1. Matched zero-motion control: NON-selected blue point-like targets (mostly quasars / compact galaxies / distant halo stars,
   motion ~0): counts per VIS bin and core width of PM/sigma_eff per axis (should be ~1 if k carries over to faint blue sources).
2. Parallax stack: inverse-variance mean parallax (empirical errors, Gaia zero-point removed) for selected blue movers,
   non-selected blue targets (zero-point check for blue point sources), and selected red movers (VIS-J > 1).
3. Bound test: faintest absolute VIS magnitude at which the object could still be bound to the Galaxy, using the 3-sigma lower
   limit of its PM and v_tan <= 600 km/s: M_min = VIS - 5 log10(d_max / 10 pc), d_max = 600 / (4.74 mu_low). A non-degenerate
   star with VIS-J < 0.5 is far brighter than M_VIS ~ 8, so M_min > 10 means it cannot be a bound main-sequence/subdwarf star.
4. Pre-registered exclusion: Roman nn_distance < 1" (rnn) among the selected.
Usage: python -I eu_wd.py <caldir>"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eu_std2 import load, calib, rule, targets
mad = lambda v: 1.4826 * np.median(np.abs(np.asarray(v) - np.median(v))) if len(v) else np.nan

cd = sys.argv[1]
F = load(cd); k, fl, _ = calib(cd, F); F["sel"], F["seff"], _ = rule(F, k, fl)
M = pd.read_csv(os.path.join(cd, "gaia_compare.csv"))[["rid", "cid", "parallax", "parallax_error", "phot_g_mean_mag", "ruwe"]].merge(F[["rid", "cid", "plx", "splx"]], on=["rid", "cid"])
M = M[(M.ruwe < 1.4) & (M.phot_g_mean_mag >= 18) & (M.phot_g_mean_mag < 21)]
zp = np.median(M.plx - M.parallax); kp = mad((M.plx - M.parallax - zp) / np.hypot(M.splx, M.parallax_error))
F["plx_c"] = F.plx - zp; F["splx_e"] = kp * F.splx
T = targets(F) & np.isfinite(F.mvis) & np.isfinite(F.mj)
F["vj"] = F.mvis - F.mj
blue = T & (F.vj < 0.5); red = T & (F.vj > 1.0)
print(f"k = {k:.2f}; parallax zero-point {zp:+.2f} mas, inflation {kp:.2f}")
print("1. blue point-like targets by VIS bin: n, selected, and for NON-selected: median PM/seff (x,y), core width (MAD) of PM/seff (x,y)")
for lo, hi in ((20, 21), (21, 22), (22, 23), (23, 24), (24, 25.5)):
    b = blue & (F.mvis >= lo) & (F.mvis < hi); ns = F[b & ~F.sel]
    zx, zy = ns.pm5x / ns.seff, ns.pm5y / ns.seff
    print(f"   VIS {lo}-{hi}: n {b.sum():4d}  selected {(b & F.sel).sum():3d}  non-selected z median {np.median(zx):+.2f} {np.median(zy):+.2f}  core width {mad(zx):.2f} {mad(zy):.2f}")
def stack(s, lab):
    w = 1 / s.splx_e ** 2; m = np.sum(w * s.plx_c) / np.sum(w); e = 1 / np.sqrt(np.sum(w))
    print(f"   {lab:42s} n {len(s):5d}  weighted mean parallax {m:+.2f} +- {e:.2f} mas   (median {np.median(s.plx_c):+.2f})")
print("2. parallax stacks (VIS 21-25.5):")
r = (F.mvis >= 21) & (F.mvis < 25.5)
stack(F[blue & F.sel & r], "selected blue movers")
stack(F[blue & ~F.sel & r], "non-selected blue targets (control)")
stack(F[red & F.sel & r], "selected red movers (VIS-J > 1)")
stack(F[red & ~F.sel & r], "non-selected red targets")
print("3. bound test (M_min: faintest absolute VIS magnitude allowing v_tan <= 600 km/s at the 3-sigma PM lower limit):")
S = F[T & F.sel].copy()
S["mu_low"] = (S.p5 - 3 * S.seff).clip(lower=0.1)
S["dmax"] = 600 / (4.74 * S.mu_low / 1000); S["M_min"] = S.mvis - 5 * np.log10(S.dmax / 10)
for lab, s in (("blue (VIS-J < 0.5)", S[S.vj < 0.5]), ("intermediate (0.5-1)", S[(S.vj >= 0.5) & (S.vj <= 1)]), ("red (VIS-J > 1)", S[S.vj > 1])):
    print(f"   {lab:22s} n {len(s):3d}  M_min range {s.M_min.min():.1f} - {s.M_min.max():.1f}  (n with M_min > 10: {(s.M_min > 10).sum()})")
print("4. Roman nearest-neighbour distance among selected: n with rnn < 1\":", int((S.rnn < 1).sum()), " min rnn", round(float(S.rnn.min()), 2))
pd.set_option("display.width", 250)
B = S[S.vj < 0.5].sort_values("mvis")
print(B[["ex", "ey", "mvis", "vj", "p5", "seff", "mu_low", "M_min", "plx_c", "splx_e", "rnn", "rchi5"]].round(2).to_string())
B.to_csv(os.path.join(cd, "blue_movers.csv"), index=False)
