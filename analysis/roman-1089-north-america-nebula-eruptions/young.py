"""Published young-star lists of the nebula in one table, merged within 1 arcsec. usage: young.py <lists dir> <out parquet>"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
USE = [("J_ApJS_193_25.tsv", "J_ApJS_193_25_ysos", "Rebull2011"), ("J_ApJS_193_25.tsv", "J_ApJS_193_25_table8", "Rebull2011t8"), ("J_ApJ_697_787.tsv", "J_ApJ_697_787_table4", "Guieu2009"),
       ("J_ApJ_904_146.tsv", "J_ApJ_904_146_table3", "Fang2020"), ("J_ApJ_904_146.tsv", "J_ApJ_904_146_table4", "Fang2020t4"), ("J_ApJ_899_128.tsv", "J_ApJ_899_128_table2", "Kuhn2020"), ("J_ApJ_899_128.tsv", "J_ApJ_899_128_table7", "Kuhn2020new")]


def sexa(s, h):
    p = s.split(); sg = -1 if p[0].startswith("-") else 1; v = abs(float(p[0])) + float(p[1]) / 60 + float(p[2]) / 3600; return sg * v * (15 if h else 1)


out = []
for f, t, tag in USE:
    b = next(x for x in (Path(sys.argv[1]) / f).read_text("utf-8", "replace").split("#Table\t")[1:] if x.split(":")[0].strip() == t)
    L = [l.split("\t") for l in b.splitlines() if l and l[0] != "#"]; i = next(k for k, r in enumerate(L) if any("RAJ2000" in c for c in r)); H = L[i]; D = [r for r in L[i + 3:] if len(r) == len(H)]
    v = pd.DataFrame(D, columns=H); a, d = v["_RAJ2000"].str.strip(), v["_DEJ2000"].str.strip(); sx = " " in a.iloc[0]
    v["ra"] = [sexa(x, True) if sx else float(x) for x in a]; v["dec"] = [sexa(x, False) if sx else float(x) for x in d]; v["src"] = tag; print(tag, len(v), list(H)[:44]); print("   ", [x.strip() for x in D[0]][:44]); out.append(v)
m = pd.concat([v[["ra", "dec", "src"]].assign(row=range(len(v))) for v in out], ignore_index=True)
P = np.c_[m.ra * np.cos(np.radians(44.3)) * 3600, m.dec * 3600]; lab = np.arange(len(m))
for i, j in sorted(cKDTree(P).query_pairs(1.0)):
    lab[lab == lab[j]] = lab[i]
g = m.assign(g=lab).groupby("g").agg(ra=("ra", "first"), dec=("dec", "first"), src=("src", lambda s: "+".join(sorted(set(s)))), n=("src", "nunique")).reset_index(drop=True)
g.to_parquet(sys.argv[2]); pd.concat([v[[c for c in v if c not in ("_RAJ2000", "_DEJ2000")]].astype({c: str for c in v if c not in ("ra", "dec", "_RAJ2000", "_DEJ2000")}) for v in out]).to_parquet(str(sys.argv[2]).replace(".parquet", "_all.parquet"))
print("rows", len(m), "merged", len(g), "in two or more lists", (g.n > 1).sum())
