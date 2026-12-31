import sys, json, numpy as np, pandas as pd
sys.path.insert(0, sys.argv[1]); import classes as c
A = json.load(open(sys.argv[1] + "/RULES_A2.json")); V = pd.read_csv(sys.argv[2])
for n, g in V.groupby("name"):
    for w in ("w1", "w2"):
        q = g[np.isfinite(g[w])]
        if len(q) < 15: continue
        ok, r = c.regular(q.mjd, q[w], q["e" + w], A, season=True); print(n, w, len(q), ok, np.round(r, 3), "|", " ".join(f"{x:.2f}" for x in q[w]) if ok else "")
