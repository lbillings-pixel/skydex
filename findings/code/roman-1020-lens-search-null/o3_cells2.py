"""List the remaining sky cells for lens round 3: cells that pass the same linear-feature and depth rule as o3_cells.py,
hold at least one lens-galaxy target, and were not already fetched in round 2.

Usage: python -I o3_cells2.py <catdir> <targets.csv> <done_pick.csv> <out.csv>
Order: most red targets first (so a partial download still covers the richest cells). Prints counts and GB (0.19 GB/cell).
"""
import glob, os, sys
import numpy as np, pandas as pd
catdir, tpath, donep, outp = sys.argv[1:5]
T = pd.read_csv(tpath); done = set(pd.read_csv(donep).cell)
rows = []
for p in sorted(glob.glob(os.path.join(catdir, "*_f158.parquet"))):
    cell = os.path.basename(p).rsplit("_", 1)[0]
    try: c = pd.read_parquet(p, columns=["kron_abmag", "kron_flux", "kron_flux_err", "ellipticity", "semimajor"])
    except Exception: continue
    sn5 = c[(c.kron_flux > 5 * c.kron_flux_err) & np.isfinite(c.kron_abmag)]
    depth = float(sn5.kron_abmag.quantile(0.9)) if len(sn5) > 50 else np.nan
    rows.append((cell, len(c), depth, int(((c.ellipticity > 0.85) & (c.semimajor > 0.4)).sum())))
C = pd.DataFrame(rows, columns=["cell", "nsrc", "depth90", "nlinear"])
ok = (C.nlinear <= C.nlinear.quantile(0.8)) & (C.depth90 >= C.depth90.median())
n = T.groupby("cell").size().rename("n_targets"); nr = T[T.red].groupby("cell").size().rename("n_red")
C = C.join(n, on="cell").join(nr, on="cell").fillna({"n_targets": 0, "n_red": 0})
for name, sel in (("rule-passing", ok), ("all", C.cell.notna())):
    R = C[sel & ~C.cell.isin(done) & (C.n_targets > 0)].sort_values(["n_red", "n_targets"], ascending=False)
    tg = T[T.cell.isin(R.cell)]
    print(f"{name}, not done, with targets: {len(R)} cells, {len(tg)} target rows ({int(tg.red.sum())} red), "
          f"{tg.k.nunique()} unique targets, {0.19 * len(R):.0f} GB")
    if name == "rule-passing": R.to_csv(outp, index=False)
