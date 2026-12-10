"""Parallax stack of subsets of the 12 blue candidates, using exactly the eu_plxtests.py 'b_flat_blue' recipe (flat blue
zero-point = median ours - Gaia of Gaia stars G 19-21, RUWE < 1.4, VIS-J < 0.5, both tiles pooled; per-object error =
k_p x formal, k_p per tile from Gaia stars G 18-21). Subsets: all 12 (must reproduce eu_plxtests), motion confirmed by the
Legacy Surveys (eu/ls/ls_movers.csv: sig_along >= 3, |sig_perp| < 3), and the rest.
Usage: python -I eu_plxsub.py <ls_movers.csv> <caldir> [...]"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eu_std2 import load, calib, rule, targets
mad = lambda v: 1.4826 * np.median(np.abs(np.asarray(v) - np.median(v)))
LS = pd.read_csv(sys.argv[1]); rows, GA = [], []
for cd in sys.argv[2:]:
    F = load(cd); k, fl, _ = calib(cd, F); F["sel"], F["seff"], _ = rule(F, k, fl)
    M = pd.read_csv(os.path.join(cd, "gaia_compare.csv")).merge(F[["rid", "cid", "plx", "splx", "mvis", "mj"]], on=["rid", "cid"], suffixes=("_g", ""))
    M["vj"] = M.mvis - M.mj; GA.append(M)
    m = M[(M.ruwe < 1.4) & (M.phot_g_mean_mag >= 18) & (M.phot_g_mean_mag < 21)]
    kp = mad((m.plx - m.parallax - np.median(m.plx - m.parallax)) / np.hypot(m.splx, m.parallax_error))
    F["vj"] = F.mvis - F.mj; F["se"] = kp * F.splx; F["tile"] = cd
    B = F[targets(F) & F.sel & np.isfinite(F.vj) & (F.vj < 0.5) & (F.mvis >= 21) & (F.mvis < 25.5)]
    rows.append(B.merge(LS[LS.tile == cd][["rid", "cid", "sig_along", "sig_perp"]], on=["rid", "cid"], how="left"))
B = pd.concat(rows, ignore_index=True); G = pd.concat(GA)
g = G[(G.ruwe < 1.4) & (G.phot_g_mean_mag >= 19) & (G.phot_g_mean_mag < 21)]
zp = np.median((g.plx - g.parallax)[g.vj < 0.5]); B["pc"] = B.plx - zp
B["conf"] = (B.sig_along >= 3) & (B.sig_perp.abs() < 3)
def wm(d): w = 1 / d.se ** 2; return np.sum(w * d.pc) / np.sum(w), 1 / np.sqrt(np.sum(w))
print(f"flat blue zero-point {zp:+.2f} mas")
for lab, d in (("all 12", B), ("motion confirmed by the Legacy Surveys", B[B.conf]), ("not confirmed (untestable or < 3 sigma)", B[~B.conf])):
    m, e = wm(d); print(f"{lab}: n {len(d)}  stacked parallax {m:+.2f} +- {e:.2f} mas")
