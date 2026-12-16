"""Diagnostic (red team r2 finding 4; orbit statistic added after final review r5): a real signal just below a
threshold can lift small injections over it. For each star without a detection and each statistic (orbit,
curvature), the fraction of injections with P < 70 d and M < 0.5 M_J (which add almost no signal) that pass that
statistic's threshold. A star is flagged (lifted = True) when, for either statistic, real S >= 0.85 T and that
fraction >= 0.1; stars passing such injections with a low real S/T are genuinely sensitive and are not flagged.
Writes diag/curv_trigger.csv."""
import json, os
import numpy as np, pandas as pd
fin = json.load(open("out/final_b.json"))
NB = [(20, 30), (30, 40), (40, 60), (60, 90), (90, 10 ** 6)]
Th = {s: {eval(k.split("_", 1)[1]): v[0] for k, v in fin["thresholds"].items() if k.startswith(s)} for s in ("orb", "curv")}
L = pd.read_csv("out/limits_summary_b.csv", dtype={"source_id": "int64"})
out = []
for r in L[~L.detected].itertuples():
    f = next(f"out/{d}/{r.source_id}.npz" for d in ("stage1_b", "stage2_b") if os.path.exists(f"out/{d}/{r.source_id}.npz"))
    z = np.load(f)
    b = next(b for b in NB if b[0] <= r.n < b[1])
    sel = (z["inj_P"] < 70) & (z["inj_M"] < 0.5)
    row = dict(source_id=r.source_id, name=r.name, n=r.n)
    for s in ("orb", "curv"):
        T = Th[s][b]
        row[f"S_{s}_over_T"] = float(z[f"S_{s}"]) / T
        row[f"{s}_trigger_frac"] = float(np.mean(z[f"inj_{s}"][sel] >= T))
    row["lifted"] = any(row[f"S_{s}_over_T"] >= 0.85 and row[f"{s}_trigger_frac"] >= 0.1 for s in ("orb", "curv"))
    out.append(row)
o = pd.DataFrame(out); o.to_csv("diag/curv_trigger.csv", index=False)
print(len(o), "stars; lifted:", int(o.lifted.sum()))
print(o[o.lifted].round(3).to_string())
