"""Distance of each candidate's forced colours inside the frozen cut edges (pf/rule.json), in mag and in sigma
(steelman, 2026-12-11). F087-F129 is in sigma only where F087 is measured (S/N >= 3); a 2-sigma limit has no sigma.
Usage: python -I pf_margins.py pf/rule.json pf/candidates_final.csv pf/forced4_bands.csv"""
import json, sys
import numpy as np, pandas as pd
R = json.load(open(sys.argv[1])); C = pd.read_csv(sys.argv[2]); B = pd.read_csv(sys.argv[3])
e = (B.set_index(["name", "filter"]).err / B.set_index(["name", "filter"]).flux * 1.0857)
rows = []
for r in C.itertuples():
    s1 = np.hypot(e[(r.name, "f129")], e[(r.name, "f158")]); s2 = np.hypot(e[(r.name, "f158")], e[(r.name, "f184")])
    s3 = np.hypot(e.get((r.name, "f106"), np.nan), e[(r.name, "f129")])
    meas = r.c087_129_kind == "measured"
    s4 = np.hypot(e.get((r.name, "f087"), np.nan), e[(r.name, "f129")]) if meas else np.nan
    m = dict(tier=r.tier, name=r.name, C1=R["c129_158_max"] - r.c129_158, C2=R["c158_184_max"] - r.c158_184, C3=r.c106_129 - R["c106_129_min"],
             C4=(r.c087_129 - R["c087_129_min"]) if meas else np.nan, C4_kind=r.c087_129_kind if isinstance(r.c087_129_kind, str) else "no F087")
    m.update(C1_sig=m["C1"] / s1, C2_sig=m["C2"] / s2, C3_sig=m["C3"] / s3, C4_sig=m["C4"] / s4 if meas else np.nan)
    rows.append(m)
O = pd.DataFrame(rows)
for t, g in O.groupby("tier"):
    print(f"tier {t} ({len(g)}): smallest margin inside each cut, mag (sigma): C1 {g.C1.min():.2f} ({g.C1_sig.min():.1f}), "
          f"C2 {g.C2.min():.2f} ({g.C2_sig.min():.1f}), C3 {g.C3.min():.2f} ({g.C3_sig.min():.1f}), "
          f"C4 measured {g.C4.min():.2f} ({g.C4_sig.min():.1f}); F087 measured {int((g.C4_kind == 'measured').sum())}, "
          f"lower limit {int((g.C4_kind == 'lower limit').sum())}, none {int((g.C4_kind == 'no F087').sum())}")
lo = O[O.C4_sig < 2].sort_values("C4_sig")
print(f"candidates whose measured F087-F129 passes C4 by < 2 sigma: {len(lo)}")
for r in lo.itertuples():
    print(f"  tier {r.tier} {r.name}: C4 margin {r.C4:.2f} mag = {r.C4_sig:.1f} sigma")
pd.set_option("display.width", 200)
print(O.round(2).to_string(index=False))
