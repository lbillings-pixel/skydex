"""Choose sky cells for the pixel lens search by a rule fixed before any pixels are looked at.

Usage: python -I o3_cells.py <catdir> <targets.csv> <budget_GB> <out.csv>
Rule: drop the 20% of cells with the most linear features (spikes, trails) and cells shallower than the median;
then pick cells greedily by the number of red lens-galaxy targets not already covered by a picked cell, until the
F087 + F158 data arrays (about 0.2 GB per cell) reach the budget. This favours groups and clusters.
"""
import glob, os, sys
import numpy as np, pandas as pd
catdir, tpath, budget, outp = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]
T = pd.read_csv(tpath); R = T[T.red]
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
print(len(C), "cells;", int(ok.sum()), "pass the linear-feature and depth rule | depth90 median", round(C.depth90.median(), 2))
pool = set(C.cell[ok]); byc = {c: set(g.k) for c, g in R[R.cell.isin(pool)].groupby("cell")}
chosen, seen, gb, cum = [], set(), 0.0, []
while byc and gb + 0.2 <= budget:
    c = max(byc, key=lambda k: len(byc[k] - seen)); new = byc.pop(c) - seen
    if not new: break
    chosen.append(c); seen |= new; gb += 0.2; cum.append((c, len(new), len(seen), round(gb, 1)))
O = pd.DataFrame(cum, columns=["cell", "new_red_targets", "cum_red_targets", "cum_GB"]).merge(C, on="cell")
O.to_csv(outp, index=False)
alltg = T[T.cell.isin(chosen)].drop_duplicates("k")
print(len(O), "cells,", int(O.cum_red_targets.iloc[-1]), "red targets,", len(alltg), "targets in all,", O.cum_GB.iloc[-1], "GB")
for q in (25, 50, 100, 150, 200, len(O)):
    if q <= len(O): print(f"  first {q} cells: {O.cum_red_targets.iloc[q - 1]} red targets ({O.cum_GB.iloc[q - 1]} GB)")
print("fields:", O.cell.str[:6].value_counts().head(12).to_dict())
print("area ~", round(len(O) * (5000 * 0.056 / 3600) ** 2, 2), "deg2 (cells overlap a little)")
