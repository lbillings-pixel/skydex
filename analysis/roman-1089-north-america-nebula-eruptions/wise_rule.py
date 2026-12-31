"""How far is one star from the words "long eruption candidate" (amendment A2: every WISE visit from some date to the last, at least 2 years, brighter by 0.7 mag than the median of all earlier visits, at least 3)?
usage: wise_rule.py <RULES_A2.json> <visits.csv> <name>"""
import sys, json, numpy as np, pandas as pd
E = json.load(open(sys.argv[1]))["long_change"]; v = pd.read_csv(sys.argv[2]); v = v[v.name == sys.argv[3]].sort_values("mjd"); t = v.mjd.values; Y = lambda m: 2000 + (m - 51544.5) / 365.25
for w in ("w1", "w2"):
    m = v[w].values; L = [(np.median(m[:i]) - m[i:].max(), np.median(m[:i]) - np.median(m[i:]), t[i]) for i in range(E["min_before"], len(t)) if t[-1] - t[i] >= E["min_years"] * 365.25]; a, b = max(L), max(L, key=lambda q: q[1])
    print(f"{w}: {len(m)} visits, {Y(t[0]):.1f} to {Y(t[-1]):.1f} | rule needs {E['wise_mag']} for every later visit; best start {Y(a[2]):.1f}: every later visit brighter by {a[0]:.2f} | median of the later visits brighter by at most {b[1]:.2f} (start {Y(b[2]):.1f}) | met: {a[0] >= E['wise_mag']}")
    k = Y(t) < 2011.5; print(f"    against the {k.sum()} visits of 2010 alone: every visit from 2016.8 on brighter by {np.median(m[k]) - m[Y(t) > 2016.8].max():.2f}, median {np.median(m[k]) - np.median(m[Y(t) > 2016.8]):.2f}")
