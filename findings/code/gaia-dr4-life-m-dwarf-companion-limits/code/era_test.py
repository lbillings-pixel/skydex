"""Prereg epoch/colour systematics test, controls only, before any target statistic: per control the 5-parameter
residuals normalised by the formal errors; ratio RMS(after 2018.5) / RMS(before). Per 1-mag G bin: median ratio and
bootstrap 95% interval (2000 resamples, seed 1). Trigger: median > 1.3 and interval excludes 1 in any bin.
Writes out/era_test.csv and data/era_scaling.json."""
import json

import numpy as np
import pandas as pd

import dr4epoch as de
import search as S
from search_c import epoch_year

c = pd.read_csv("data/controls.csv", dtype={"source_id": "int64"})
rows = []
for r in c.itertuples():
    try:
        d, sig, _ = S.prepare(f"data/ep/ep_{r.source_id}.csv", 0.0)
    except (FileNotFoundError, KeyError):
        continue
    if sig is None:
        continue
    A5 = de.design5(d)
    res = (d.w.values - A5 @ de.wls(A5, d.w.values, sig)[0]) / sig
    late = epoch_year(d) >= 2018.5
    if late.sum() < 5 or (~late).sum() < 5:
        continue
    rows.append(dict(source_id=r.source_id, G=r.phot_g_mean_mag, bp_rp=r.bp_rp, n=len(d),
                     rms_early=np.sqrt(np.mean(res[~late] ** 2)), rms_late=np.sqrt(np.mean(res[late] ** 2))))
t = pd.DataFrame(rows)
t["ratio"] = t.rms_late / t.rms_early
t.to_csv("out/era_test.csv", index=False)
rng = np.random.default_rng(1)
summ, trig = [], False
for lo in range(6, 16):
    x = t[(t.G >= lo) & (t.G < lo + 1)].ratio.values
    if len(x) < 5:
        continue
    bs = [np.median(rng.choice(x, len(x))) for _ in range(2000)]
    lo95, hi95 = np.percentile(bs, [2.5, 97.5])
    hit = bool(np.median(x) > 1.3 and lo95 > 1)
    trig |= hit
    summ.append(dict(G=f"{lo}-{lo + 1}", n=len(x), median=round(float(np.median(x)), 3), ci=[round(lo95, 3), round(hi95, 3)],
                     trigger=hit))
for s in summ:
    print(s)
print("TRIGGER:", trig)
json.dump({"apply": trig, "bins": summ, "n_controls": len(t)}, open("data/era_scaling.json", "w"), indent=1)
