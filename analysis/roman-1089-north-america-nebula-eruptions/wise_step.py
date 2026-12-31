"""the step between the WISE visits of 2010 and those from 2013 on, by brightness, for the whole WISE test set (saturated stars jump). usage: wise_step.py <visits.csv>"""
import sys
import numpy as np, pandas as pd
V = pd.read_csv(sys.argv[1]); S = []
for n, g in V.groupby("name"):
    S.append(dict(name=n, **{w: g[g.mjd > 56600][w].median() for w in ("w1", "w2")}, **{"d" + w: g[g.mjd > 56600][w].median() - g[g.mjd < 55700][w].median() for w in ("w1", "w2")}))
S = pd.DataFrame(S)
for w, B in (("w1", [0, 5, 6, 7, 8, 9, 10, 12, 15]), ("w2", [0, 4, 5, 6, 7, 8, 9, 12, 15])):
    for lo, hi in zip(B[:-1], B[1:]):
        q = S[S[w].between(lo, hi) & S["d" + w].notna()]; print(f"{w.upper()} {lo} to {hi}: {len(q)} stars, median step {q['d' + w].median():+.2f}, brighter by more than 0.7: {(q['d' + w] < -.7).sum()}")
