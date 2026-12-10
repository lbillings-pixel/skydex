"""Stellar false-positive test: subtract each Gaia DR3 star's proper motion from ours (full and Euclid-only fits), which
turns every Gaia-matched target into a stationary point source carrying our real point-source errors, then apply the
identical selection rule (eu_std2.rule) to the residuals. Usage: python -I eu_gaianull.py <caldir> [...]"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eu_std2 import load, calib, rule, targets
tot_n = tot_p = 0
for cd in sys.argv[1:]:
    F = load(cd); k, fl, _ = calib(cd, F)
    G = pd.read_csv(os.path.join(cd, "gaia_compare.csv"))[["rid", "cid", "pmra", "pmdec", "pmra_error", "pmdec_error", "phot_g_mean_mag"]]
    R = F.merge(G, on=["rid", "cid"], how="inner"); R = R[targets(R) & np.isfinite(R.pmra)].copy()
    for a, g in (("pm5x", "pmra"), ("pm5y", "pmdec"), ("pme5x", "pmra"), ("pme5y", "pmdec")): R[a] = R[a] - R[g]
    R["p5"] = np.hypot(R.pm5x, R.pm5y); R["pe5"] = np.hypot(R.pme5x, R.pme5y)
    R["sp5"] = np.hypot(R.sp5, np.hypot(R.pmra_error, R.pmdec_error) / np.sqrt(2) / k)  # Gaia error added (small)
    s, seff, _ = rule(R, k, fl); R["z"] = R.p5 / seff
    print(f"{cd}: Gaia-matched targets {len(R)} (VIS {R.mvis.min():.1f}-{R.mvis.max():.1f}); residual |PM|/sigma_eff >= 5: {int((R.z >= 5).sum())}; pass the full rule: {int(s.sum())}")
    for lo, hi in ((15, 19), (19, 20), (20, 21), (21, 23)):
        b = (R.mvis >= lo) & (R.mvis < hi); print(f"   VIS {lo}-{hi}: n {int(b.sum()):4d}  >=5 sigma {int((b & (R.z >= 5)).sum()):3d}  pass rule {int((b & s).sum())}")
    tot_n += len(R); tot_p += int(s.sum())
print(f"total: {tot_p} of {tot_n} stationary-equivalent point sources pass (95% upper limit on the rate {3.0 / tot_n if tot_p == 0 else float('nan'):.4f} if none)")
