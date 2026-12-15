"""Population noise model s(G): median per-star 5-parameter excess noise in 1-mag G bins, N-group stars with
RUWE < 1.4 and no DR4 NSS solution. Uses only the 5-parameter fit. Writes data/noise_model.csv and
data/s40_jitter5.csv."""
import numpy as np
import pandas as pd

import search

s = pd.read_csv("data/s40.csv", dtype={"source_id": "int64"})
rows = []
for r in s.itertuples():
    p = f"data/ep/ep_{r.source_id}.csv"
    try:
        j, n = search.jitter_5par(p)
    except Exception as ex:  # noqa
        j, n = np.nan, 0
    rows.append(dict(source_id=r.source_id, jit5=j, n_transit=n))
jt = pd.DataFrame(rows)
jt.to_csv("data/s40_jitter5.csv", index=False)
s = s.merge(jt, on="source_id")
use = s[(~s.polluted) & (s.ruwe < 1.4) & s.nss_types.isna() & s.jit5.notna()]
edges = list(np.arange(np.floor(use.phot_g_mean_mag.min()), np.ceil(use.phot_g_mean_mag.max()) + 1, 1.0))
# merge bins with < 10 stars into the neighbour toward the middle
while True:
    cnt = np.histogram(use.phot_g_mean_mag, edges)[0]
    small = [k for k, c in enumerate(cnt) if c < 10]
    if not small or len(edges) <= 2:
        break
    k = small[0]
    del edges[k + 1 if k < len(cnt) - 1 else k]
out = []
for lo, hi in zip(edges[:-1], edges[1:]):
    x = use[(use.phot_g_mean_mag >= lo) & (use.phot_g_mean_mag < hi + (1e-9 if hi == edges[-1] else 0))]
    out.append(dict(g_lo=lo, g_hi=hi, n=len(x), s_G=float(np.median(x.jit5)),
                    q16=float(np.percentile(x.jit5, 16)), q84=float(np.percentile(x.jit5, 84))))
nm = pd.DataFrame(out)
nm.to_csv("data/noise_model.csv", index=False)
print(nm.to_string())


def s_of_G(G, nm=nm):
    k = np.clip(np.searchsorted(nm.g_hi.values, G, side="right"), 0, len(nm) - 1)
    return float(nm.s_G.values[k])
