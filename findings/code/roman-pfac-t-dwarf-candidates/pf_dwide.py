"""Wider distance ranges where the fitted subtype range rests on <= 3 library spectra (advisor review 2026-12-11):
envelope over [min(range) - 1, max(range) + 1] subtypes, same error terms as pf_type.py (0.39 mag M_J scatter, the
F129 error, A9 +-0.25 mag), M_F129 from pf/templates.csv. Adds d_lo_wide / d_hi_wide (= d_lo / d_hi when n_ok > 3) and
n_ok to the final table. Usage: python -I pf_dwide.py pf/candidates_final.csv pf/type5_all.csv pf/templates.csv pf/forced4_bands.csv"""
import sys
import numpy as np, pandas as pd
P, T5, TP, B = (pd.read_csv(f) for f in sys.argv[1:5])
TP = TP.set_index("sptnum")
e129 = B[B["filter"] == "f129"].set_index("name").err / B[B["filter"] == "f129"].set_index("name").flux * 1.0857
P = P.drop(columns=[c for c in ("n_ok", "d_lo_wide", "d_hi_wide") if c in P.columns]).merge(T5[["name", "n_ok", "spt_range", "m129"]], on="name")
lo_w, hi_w = [], []
for r in P.itertuples():
    if r.n_ok > 3:
        lo_w.append(r.d_lo); hi_w.append(r.d_hi); continue
    a, b = (int(float(v)) for v in r.spt_range.split("-"))
    Ms = np.array([TP.loc[float(k), "M_F129"] for k in range(a - 1, b + 2) if float(k) in TP.index and np.isfinite(TP.loc[float(k), "M_F129"])])
    sd = np.sqrt(0.39 ** 2 + e129[r.name] ** 2 + 0.25 ** 2)
    lo_w.append(float(np.min(10 ** ((r.m129 - Ms - sd) / 5 + 1)))); hi_w.append(float(np.max(10 ** ((r.m129 - Ms + sd) / 5 + 1))))
P["d_lo_wide"], P["d_hi_wide"] = lo_w, hi_w
P = P.drop(columns=["spt_range", "m129"])
P.to_csv(sys.argv[1], index=False)
print(P[P.n_ok <= 3][["tier", "name", "best", "type_range", "n_ok", "d_pc", "d_lo", "d_hi", "d_lo_wide", "d_hi_wide"]].round(0).to_string(index=False))
