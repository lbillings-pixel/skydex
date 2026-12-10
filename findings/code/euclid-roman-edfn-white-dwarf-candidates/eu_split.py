"""Is a Roman 'neighbour' a real second source or a split cluster of the target? For a selected mover (by RA/Dec in
std_char.csv), take the Roman object clusters within 0.6", assign each Roman detection within 0.6" to the nearer cluster,
and count exposures holding detections of both (a real pair is detected separately in the same exposure).
Usage: python -I eu_split.py <caldir> <ra> <dec>"""
import sys, os, numpy as np, pandas as pd
cd, ra, de = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
S = pd.read_csv(os.path.join(cd, "std_char.csv")); s = S.iloc[((S.ra - ra).abs() + (S.dec - de).abs()).idxmin()]
O = pd.read_parquet(os.path.join(cd, "rom_objects.parquet")); D = pd.read_parquet(os.path.join(cd, "rom_det.parquet"))
near = O[np.hypot(O.rx - s.rx, O.ry - s.ry) < 0.6]
print(f"target rid {int(s.rid)} at ({s.rx:.3f}, {s.ry:.3f}); Roman clusters within 0.6\":")
print(near[["rx", "ry", "rn", "rnights", "rnn", "m_f146", "m_f184"]].assign(sep=np.hypot(near.rx - s.rx, near.ry - s.ry)).round(3).to_string())
d = D[np.hypot(D.xa - s.rx, D.ya - s.ry) < 0.6].copy()
d["c"] = [near.index[np.argmin(np.hypot(near.rx.values - x, near.ry.values - y))] for x, y in zip(d.xa, d.ya)]
key = ["visit", "exp", "det"]; per = d.groupby(key).c.nunique()
print(f"Roman detections within 0.6\": {len(d)} in {len(per)} exposures; exposures with detections in BOTH clusters: {int((per > 1).sum())}")
print(d.groupby("c").agg(n=("t", "size"), t_min=("t", "min"), t_max=("t", "max"), filters=("filt", lambda v: ",".join(sorted(set(v)))), nn_med=("nn_distance", "median")).round(2).to_string())
print(f"cluster used for the fit: rid {int(s.rid)}")
