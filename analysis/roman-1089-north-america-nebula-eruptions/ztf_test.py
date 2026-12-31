"""period rule of A2/A3 on ZTF light curves of Miras and of the known variables. usage: ztf_test.py <RULES_A2.json> <targets.csv> <ztf dir>"""
import sys, json; from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import classes as c
A = json.load(open(sys.argv[1])); T = pd.read_csv(sys.argv[2])
for i, n in enumerate(T.name):
    q = pd.read_csv(Path(sys.argv[3]) / f"z_{i}.csv"); q = q[q.catflags < 32768]; o = []
    for oid, g in q.groupby("oid"):
        g = g.groupby(g.mjd.astype(int)).agg(t=("mjd", "mean"), m=("mag", "median"), e=("magerr", "median")); ok, p = c.regular(g.t, g.m, g.e, A)
        o.append(f"{len(g)}n {'REG' if ok else '-'} " + (f"P{p[0]:.0f} {p[1]:.2f} half {p[2]:.2f} slow {p[4]:.2f}" if p else ""))
    print(n, len(q), "|", " ; ".join(o))
