"""Positive control: Gaia DR3 white dwarfs (BP-RP < 1.0, M_G > 10, parallax/error > 5) matched in our catalogues.
Prints our proper motion vs Gaia's, our raw parallax and our parallax with the flat blue zero-point (median ours - Gaia of
Gaia stars G 19-21, RUWE < 1.4, VIS-J < 0.5), and whether each passes the selection rule. Bright stars (VIS < 19) are
flagged in Euclid and their VIS-J is unreliable. Usage: python -I eu_wdctl.py <caldir> [...]"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eu_std2 import load, calib, rule, targets
for cd in sys.argv[1:]:
    G = pd.read_csv(os.path.join(cd, "gaia_compare.csv"))
    P = pd.read_parquet(os.path.join(cd, "plx_objects.parquet"))
    G = G.merge(P[["rid", "cid", "plx", "splx", "pm5x", "pm5y"]], on=["rid", "cid"], how="left")
    G["vj"] = G.mvis - G.mj
    ref = G[(G.phot_g_mean_mag >= 19) & (G.phot_g_mean_mag < 21) & (G.ruwe < 1.4) & (G.vj < 0.5) & np.isfinite(G.plx)]
    zp = np.median(ref.plx - ref.parallax)
    F = load(cd); k, fl, _ = calib(cd, F); F["sel"], F["seff"], _ = rule(F, k, fl); F["tgt"] = targets(F)
    G = G.merge(F[["rid", "cid", "sel", "tgt", "seff"]], on=["rid", "cid"], how="left")
    MG = G.phot_g_mean_mag + 5 * np.log10(G.parallax / 100)
    W = G[(G.bp_rp < 1.0) & (MG > 10) & (G.parallax / G.parallax_error > 5)]
    print(f"{cd}: flat blue zero-point {zp:+.2f} mas (Gaia n {len(ref)}); Gaia white dwarfs matched: {len(W)}")
    for r in W.itertuples():
        print(f"  Gaia {r.source_id}: G {r.phot_g_mean_mag:.2f} BP-RP {r.bp_rp:+.2f} M_G {r.phot_g_mean_mag + 5 * np.log10(r.parallax / 100):.2f} "
              f"plx {r.parallax:.2f}+-{r.parallax_error:.2f} PM {np.hypot(r.pmra, r.pmdec):.1f} | ours: VIS {r.mvis:.2f} VIS-J {r.vj:+.2f} "
              f"PM {np.hypot(r.pm5x, r.pm5y):.1f} (pmra* {r.pm5x:+.1f} vs {r.pmra:+.1f}, pmdec {r.pm5y:+.1f} vs {r.pmdec:+.1f}) sigma_eff {r.seff:.1f} "
              f"plx raw {r.plx:+.2f} corrected {r.plx - zp:+.2f} +- {r.splx:.2f} (formal) | target {r.tgt} selected {r.sel}")
