"""Transit counts after the NSS-style reader for every target (no statistic computed): N_searched for alpha.
Writes data/n_transits.csv."""
import os

import pandas as pd

import dr4epoch as de

T = pd.read_csv("data/targets.csv", dtype={"source_id": "int64"})
rows = []
for s in T.source_id:
    p = f"data/ep/ep_{s}.csv"
    if not os.path.exists(p):
        rows.append(dict(source_id=s, n_transit=-1))
        continue
    try:
        rows.append(dict(source_id=s, n_transit=len(de.read_transits(p))))
    except KeyError:  # no surviving transits
        rows.append(dict(source_id=s, n_transit=0))
pd.DataFrame(rows).to_csv("data/n_transits.csv", index=False)
t = pd.DataFrame(rows)
print("no file:", int((t.n_transit < 0).sum()), "| < 20:", int(t.n_transit.between(0, 19).sum()), "| >= 20:", int((t.n_transit >= 20).sum()))
