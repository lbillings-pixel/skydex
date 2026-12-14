"""Added 2026-12-14: summary of the time-shuffled control over more seeds.

Usage: python -I k_shufsum.py <dir with sN_objects.parquet from k_link.py --shuffle N and k_join.py> <n seeds> <out csv>

For each seed: the number of accepted tracks, and how many of them are slow real sources that survive the shuffle
(rate below 1 arcsec/h with fit scatter at most 0.05 arcsec at the true exposure times). A run with no accepted track
writes no objects file.
"""
import os
import sys

import pandas as pd

D, n, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
rows = []
for s in range(1, n + 1):
    f = os.path.join(D, f"s{s}_objects.parquet")
    O = pd.read_parquet(f) if os.path.exists(f) and os.path.getsize(f) else pd.DataFrame(columns=["rate", "rms", "n"])
    O = O if "rate" in O else pd.DataFrame(columns=["rate", "rms", "n"])
    slow = (O.rate < 1.0) & (O.rms <= 0.05)
    rows.append({"seed": s, "tracks": len(O), "slow_real_sources": int(slow.sum()), "chance_tracks": int((~slow).sum()),
                 "max_detections_of_chance_tracks": int(O.n[~slow].max()) if (~slow).any() else 0})
T = pd.DataFrame(rows)
T.to_csv(out, index=False, lineterminator="\n")
print(T.to_string(index=False))
print("tracks", T.tracks.tolist(), "sum", T.tracks.sum(), "slow", T.slow_real_sources.sum(), "chance", T.chance_tracks.sum(), "per run %.2f" % (T.chance_tracks.sum() / len(T)))
