"""Added 2026-12-14: summary of the time-shuffled control over more seeds.

Usage: python -I k_shufsum.py <dir with sN_objects.parquet> <n seeds> <out csv> [<epoch_detections.parquet of Zenodo 25075226>]

sN_objects.parquet comes from `k_link.py ... --shuffle N` followed by `k_join.py`. The linker works on the shuffled
times; the fit that k_join.py stores (rate, rms) uses the true exposure times. For each seed this counts the accepted
tracks, and how many of them are slow tracks that are straight at the true times (rate below 1 arcsec/h, scatter at most
0.05 arcsec): real slow sources that survive the shuffle. With the fourth argument, each slow track's first position
is looked up in rpinho1's detection table (within 1 arcsec). A run with no accepted track writes no usable objects file.
"""
import math
import os
import sys

import numpy as np
import pandas as pd

D, n, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
P = pd.read_parquet(sys.argv[4]) if len(sys.argv) > 4 else None
rows = []
for s in range(1, n + 1):
    f = os.path.join(D, f"s{s}_objects.parquet")
    O = pd.read_parquet(f) if os.path.exists(f) else pd.DataFrame()
    if "rate" not in O:
        O = pd.DataFrame(columns=["rate", "rms", "n", "ra_first", "dec_first"])
    slow = (O.rate < 1.0) & (O.rms <= 0.05)
    row = {"seed": s, "tracks": len(O), "slow_real_sources": int(slow.sum()), "chance_tracks": int((~slow).sum()),
           "max_detections_of_chance_tracks": int(O.n[~slow].max()) if (~slow).any() else 0}
    if P is not None:
        hit = [bool((np.hypot((P.ra_cal - r.ra_first) * math.cos(math.radians(r.dec_first)), P.dec_cal - r.dec_first) * 3600 < 1).any())
               for r in O[slow].itertuples()]
        row["slow_sources_in_rpinho1_list"] = int(sum(hit))
    rows.append(row)
T = pd.DataFrame(rows)
T.to_csv(out, index=False, lineterminator="\n")
print(T.to_string(index=False))
print("tracks", T.tracks.tolist(), "sum", T.tracks.sum(), "slow", T.slow_real_sources.sum(), "chance", T.chance_tracks.sum(),
      "per run %.2f" % (T.chance_tracks.sum() / len(T)))
