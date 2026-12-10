"""Standard branch, final rule (eu/PLAN.md Amendment 5, POST-INSPECTION). Uses the five-parameter fit (eu_plx.py).
Error model: sigma_eff = sqrt((k * sigma_formal)^2 + 3^2) mas/yr per axis, k = robust z-scatter of (ours - Gaia) for Gaia
stars G 18-21, RUWE < 1.4 (computed here). Rule, applied identically to targets and controls:
  |PM| / sigma_eff >= 5;  |PM| >= 3 x galaxy PM scatter at that VIS magnitude;  Roman >= 2 nights;
  Euclid-only PM >= 3 sigma_eff AND within 3 sigma of the full fit per axis (motion seen inside Euclid alone);
  reduced chi2 of the five-parameter fit < 3.
Targets: Euclid point-like (median point_like_prob > 0.5), VIS-detected in >= 80% of epochs, Roman-compact (rext < 0.5),
no Roman neighbour within 1" (pre-registered exclusion).
Controls (true motion 0): galaxies (plp < 0.02, Roman-extended) and WISE-colour AGN (eu_agn.py list).
Usage: python -I eu_std2.py <caldir>   -> <caldir>/std_final.csv"""
import sys, os, numpy as np, pandas as pd

mad = lambda v: 1.4826 * np.median(np.abs(np.asarray(v) - np.median(v))) if len(v) else np.nan

def load(cd):
    F = pd.read_parquet(os.path.join(cd, "pm_objects.parquet")).merge(pd.read_parquet(os.path.join(cd, "plx_objects.parquet")), on=["rid", "cid"])
    F["p5"] = np.hypot(F.pm5x, F.pm5y); F["sp5"] = np.sqrt(0.5 * (F.spm5x ** 2 + F.spm5y ** 2))
    F["pe5"] = np.hypot(F.pme5x, F.pme5y); F["spe5"] = np.sqrt(0.5 * (F.spme5x ** 2 + F.spme5y ** 2))
    return F

def calib(cd, F):
    """k from Gaia stars; galaxy PM floor by VIS magnitude (both from the real run, reused for injections)."""
    M = pd.read_csv(os.path.join(cd, "gaia_compare.csv"))[["rid", "cid", "pmra", "pmdec", "pmra_error", "pmdec_error", "phot_g_mean_mag", "ruwe"]]
    M = M.merge(F[["rid", "cid", "pm5x", "pm5y", "spm5x", "spm5y"]], on=["rid", "cid"])
    M = M[(M.ruwe < 1.4) & (M.phot_g_mean_mag >= 18) & (M.phot_g_mean_mag < 21)]
    zx = (M.pm5x - M.pmra - np.median(M.pm5x - M.pmra)) / np.hypot(M.spm5x, M.pmra_error)
    zy = (M.pm5y - M.pmdec - np.median(M.pm5y - M.pmdec)) / np.hypot(M.spm5y, M.pmdec_error)
    k = 0.5 * (mad(zx) + mad(zy))
    gal = F[(F.plp < 0.02) & (F.rext > 0.5)]
    fl = {}
    for lo in range(18, 27):
        s = gal[(gal.mvis >= lo) & (gal.mvis < lo + 1)]
        fl[lo] = 0.5 * (mad(s.pm5x) + mad(s.pm5y)) if len(s) >= 30 else np.nan
    return k, pd.Series(fl).ffill().bfill(), len(M)

def rule(F, k, fl):
    seff = np.sqrt((k * F.sp5) ** 2 + 9); seffe = np.sqrt((k * F.spe5) ** 2 + 9)
    floor = np.floor(F.mvis.fillna(26).clip(18, 26)).map(fl)
    tol = 3 * np.hypot(seff, seffe)
    agree = (F.pe5 / seffe >= 3) & (np.abs(F.pme5x - F.pm5x) < tol) & (np.abs(F.pme5y - F.pm5y) < tol)
    return (F.p5 / seff >= 5) & (F.p5 >= 3 * floor) & (F.rnights >= 2) & agree & (F.rchi5 < 3), seff, seffe

def targets(F):
    # pre-registered exclusion (eu/PLAN.md): Roman nearest neighbour within 1"
    return (F.plp > 0.5) & (F.visfrac >= 0.8) & (F.rext < 0.5) & ~(F.rnn < 1.0)

if __name__ == "__main__":
    cd = sys.argv[1]
    F = load(cd); k, fl, ng = calib(cd, F)
    F["sel"], F["seff"], F["seffe"] = rule(F, k, fl)
    print(f"error inflation k = {k:.2f} (from {ng} Gaia stars G 18-21); galaxy floor by VIS mag: {fl.round(1).to_dict()}")
    T = targets(F); G = (F.plp < 0.02) & (F.rext > 0.5)
    A = pd.read_csv(os.path.join(cd, "agn_control.csv"))[["rid", "cid"]].assign(agn=True)
    F = F.merge(A, on=["rid", "cid"], how="left"); F["agn"] = F.agn.fillna(False).astype(bool)
    print("VIS bin      targets: n  selected (rate)      galaxy control: n  selected (rate)     AGN control: n  selected")
    for lo, hi in ((17, 20), (20, 21), (21, 22), (22, 23), (23, 24), (24, 25.5)):
        b = (F.mvis >= lo) & (F.mvis < hi)
        t, g, a = F[T & b], F[G & b], F[F.agn & b]
        print(f"VIS {lo}-{hi}:  {len(t):6d} {t.sel.sum():5d} ({t.sel.mean() if len(t) else 0:.4f})      {len(g):6d} {g.sel.sum():5d} ({g.sel.mean() if len(g) else 0:.4f})      {len(a):4d} {a.sel.sum():3d}")
    S = F[T & F.sel].copy()
    S["vis_j"] = S.mvis - S.mj; S["j_h"] = S.mj - S.mh
    S["Hvis"] = S.mvis + 5 * np.log10(S.p5 / 1000) + 5
    S.sort_values("p5", ascending=False).to_csv(os.path.join(cd, "std_final.csv"), index=False)
    print(f"selected targets: {len(S)} -> std_final.csv")
