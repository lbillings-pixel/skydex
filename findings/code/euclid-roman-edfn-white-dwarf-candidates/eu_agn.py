"""Zero-motion control for faint point sources (advisor item 1): WISE-colour AGN (CatWISE2020 W1-W2 >= 0.8 Vega, W2 < 17,
unblended) matched within 1" to Euclid point-like, VIS-detected objects. Their true proper motion and parallax are ~0, so the
fraction passing the candidate rule is the false-positive rate for compact sources at the same magnitudes, and their PM/parallax
scatter is the empirical error. Rule = eu_std.py rule (sig >= 5 with sigma_eff, |PM| >= 3x galaxy floor, >= 2 Roman nights,
Euclid-only agreement), shown with and without rchi < 3. Usage: python -I eu_agn.py <caldir> <catwise.csv> <ra0> <dec0>"""
import sys, os, numpy as np, pandas as pd
from scipy.spatial import cKDTree

cd, cf, RA0, DE0 = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
mad = lambda v: 1.4826 * np.median(np.abs(v - np.median(v)))
F = pd.read_parquet(os.path.join(cd, "pm_objects.parquet")).merge(pd.read_parquet(os.path.join(cd, "plx_objects.parquet")), on=["rid", "cid"])
gal = F[(F.plp < 0.02) & (F.rext > 0.5)]
fl = pd.Series({lo: 0.5 * (mad(gal[(gal.mvis >= lo) & (gal.mvis < lo + 1)].pmx) + mad(gal[(gal.mvis >= lo) & (gal.mvis < lo + 1)].pmy))
                if ((gal.mvis >= lo) & (gal.mvis < lo + 1)).sum() >= 30 else np.nan for lo in range(18, 27)}).ffill().bfill()
F["floor"] = np.floor(F.mvis.fillna(26).clip(18, 26)).map(fl)
F["seff"] = np.sqrt((1.5 * F.spm) ** 2 + 9); F["sig"] = F.pm / F.seff
F["seffe"] = np.sqrt((1.5 * F.spme) ** 2 + 9); F["sige"] = F.pme / F.seffe
tol = 3 * np.hypot(F.seffe, F.seff)
F["rule"] = (F.sig >= 5) & (F.pm >= 3 * F.floor) & (F.rnights >= 2) & ((F.sige < 3) | ((np.abs(F.pmex - F.pmx) < tol) & (np.abs(F.pmey - F.pmy) < tol)))
P = F[(F.plp > 0.5) & (F.visfrac >= 0.8)].copy()

C = pd.read_csv(cf)
C = C[(C.w1mpro - C.w2mpro >= 0.8) & (C.w2mpro < 17) & (C.nb == 1) & (C.ab_flags.astype(str).str.strip("0") == "")]
d2r = np.pi / 180; a, dd, a0, d0 = C.ra.values * d2r, C.dec.values * d2r, RA0 * d2r, DE0 * d2r
c = np.sin(dd) * np.sin(d0) + np.cos(dd) * np.cos(d0) * np.cos(a - a0)
cx = np.degrees(np.cos(dd) * np.sin(a - a0) / c) * 3600; cy = np.degrees((np.sin(dd) * np.cos(d0) - np.cos(dd) * np.sin(d0) * np.cos(a - a0)) / c) * 3600
dist, j = cKDTree(np.c_[P.ex, P.ey]).query(np.c_[cx, cy], distance_upper_bound=1.0)
ok = np.isfinite(dist)
A = P.iloc[j[ok]].copy(); A["w1"] = C.w1mpro.values[ok]; A["w12"] = (C.w1mpro - C.w2mpro).values[ok]; A["cw_sep"] = dist[ok]
A = A.drop_duplicates(["rid", "cid"])
A.to_csv(os.path.join(cd, "agn_control.csv"), index=False)
print(f"CatWISE AGN-colour sources: {len(C)}; matched to Euclid point-like VIS-detected objects with fits: {len(A)}")
print(f"  of these with VIS-J > 2 (possible brown dwarfs, not AGN): {(A.mvis - A.mj > 2).sum()}")
for lo, hi in ((18, 21), (21, 22), (22, 23), (23, 25.5)):
    s = A[(A.mvis >= lo) & (A.mvis < hi)]; q = P[(P.mvis >= lo) & (P.mvis < hi)]
    if len(s) < 5: print(f"VIS {lo}-{hi}: AGN n {len(s)} (too few)"); continue
    print(f"VIS {lo}-{hi}: AGN n {len(s):3d}  PM median {s.pmx.median():+.2f} {s.pmy.median():+.2f}  scatter {mad(s.pmx):.2f} {mad(s.pmy):.2f}  "
          f"z-scatter (pm/seff per axis) {mad(s.pmx / s.seff):.2f} {mad(s.pmy / s.seff):.2f}  plx median {s.plx.median():+.2f} scatter {mad(s.plx):.2f} (formal {s.splx.median():.2f})  "
          f"pass rule {s.rule.sum()} ({s.rule.mean():.3f}); +rchi<3 {(s.rule & (s.rchi < 3)).sum()}  | all point-like pass rule {q.rule.mean():.3f}, +rchi<3 {(q.rule & (q.rchi < 3)).mean():.3f}")
print(f"ALL AGN: pass rule {A.rule.sum()}/{len(A)} = {A.rule.mean():.3f}; with rchi<3 {(A.rule & (A.rchi < 3)).sum()}")
