"""Each candidate's own F158 half-light radius with a standard error, from its per-visit catalogue values
(fluxfrac_radius_50 in pf/merged12), as a size statement that does not depend on a population model (advisor review
2026-12-11). se = 1.253 x 1.4826 MAD / sqrt(n) (standard error of a median). Flags whether r50 + 2 se < 0.17", the
upper end of stage-1 Q4's stellar size range (galaxies at F158 25-26.5 peak at ~0.16-0.20", pf/size.txt histogram).
Usage: python -I pf_r50.py pf/candidates_final.csv pf/merged12 <out.csv>"""
import os, sys
import numpy as np, pandas as pd
C = pd.read_csv(sys.argv[1]); rows = []
for r in C.itertuples():
    cell, sid = r.name.rsplit("_", 1)
    D = pd.read_parquet(os.path.join(sys.argv[2], cell + "_det.parquet"), columns=["sid", "filter", "fluxfrac_radius_50"])
    x = D[(D.sid == int(sid)) & (D["filter"] == "f158")].fluxfrac_radius_50.dropna().values
    med = np.median(x); se = 1.253 * 1.4826 * np.median(np.abs(x - med)) / np.sqrt(len(x))
    rows.append(dict(name=r.name, n_f158=len(x), r50_med=round(med, 4), r50_se=round(se, 4), below_017_2sig=bool(med + 2 * se < 0.17)))
O = pd.DataFrame(rows); O.to_csv(sys.argv[3], index=False); print(O.to_string(index=False))
print("r50 + 2 se < 0.17:", int(O.below_017_2sig.sum()), "of", len(O))
