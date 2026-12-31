"""WISE brightness per visit from the rows of wise_fetch.py. usage: wise.py <dir of wise_fetch.py> <out csv>"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
D = Path(sys.argv[1]); T = json.load(open(D / "targets.json")); y, x = pd.read_csv(D / "mep.csv"), pd.read_csv(D / "neo.csv"); x = x[(x.qual_frame > 0) & (x.qi_fact > 0) & (x.saa_sep > 0)]
z = pd.concat([y, x], ignore_index=True); z = z[z.mjd.notna()].sort_values(["tid", "mjd"]); rows = []
for i, name, ra, de in T:
    q = z[z.tid == i]; out = []
    for _, g in q.groupby((q.mjd.diff() > 30).cumsum()):
        r = dict(name=name, mjd=g.mjd.mean(), n=len(g), nb=g.nb.max(), sep=np.median(np.hypot((g.ra - ra) * np.cos(np.radians(de)), g.dec - de)) * 3600)
        for w in ("w1", "w2"):
            m = g[w + "mpro"][g[w + "sigmpro"].notna()]; ok = len(m) >= 3; r[w] = m.median() if ok else np.nan; r["e" + w] = max(1.4826 * (m - m.median()).abs().median() / np.sqrt(len(m)), .02) if ok else np.nan
        out.append(r)
    rows += out; o = pd.DataFrame(out)
    print("%-28s" % name, f"visits {len(o):2d} rows {len(q):4d} sep {o.sep.median():.2f} blends {int(o.nb.max())} | W2 first {o.w2.iloc[:2].mean():.2f} last {o.w2.iloc[-4:].mean():.2f} range {o.w2.max()-o.w2.min():.2f} | W1 range {o.w1.max()-o.w1.min():.2f}" if len(o) else "no WISE row within 3 arcsec")
pd.DataFrame(rows).to_csv(sys.argv[2], index=False)
