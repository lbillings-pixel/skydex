"""Outlier rate of our proper motions vs Gaia DR3 by VIS magnitude (|diff| > 3 sigma_eff on either axis), to judge
whether a single bright-star failure is typical. Also prints the diagnostics of the Gaia white dwarf 1440758225532172032.
Usage: python -I eu_brightout.py <caldir> [...]"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eu_std2 import load, calib, rule
for cd in sys.argv[1:]:
    G = pd.read_csv(os.path.join(cd, "gaia_compare.csv"))
    F = load(cd); k, fl, _ = calib(cd, F); _, F["seff"], _ = rule(F, k, fl)
    G = G.merge(F[["rid", "cid", "seff", "pm5x", "pm5y", "rchi5", "plx", "splx", "n_e"]], on=["rid", "cid"], how="left")
    G = G[np.isfinite(G.pmra) & np.isfinite(G.pm5x)]
    G["z"] = np.maximum(np.abs(G.pm5x - G.pmra), np.abs(G.pm5y - G.pmdec)) / G.seff
    G["vb"] = pd.cut(G.mvis, [15, 17, 18, 19, 20, 21, 22])
    print(cd); print(G.groupby("vb", observed=True).agg(n=("z", "size"), frac_3sig=("z", lambda v: round((v > 3).mean(), 3)), frac_4sig=("z", lambda v: round((v > 4).mean(), 3))).to_string())
    w = G[G.source_id == 1440758225532172032]
    if len(w): print(w[["phot_g_mean_mag", "bp_rp", "ruwe", "astrometric_params_solved", "mvis", "plp", "n_e", "rn", "rnights", "rchi5", "z", "rnn", "blend"]].to_string())
