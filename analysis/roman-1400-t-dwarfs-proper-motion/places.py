"""Places on the sky from Roman itself: median F129 position over exposures, for the listed sources and for the extra ones of amendment A8.
usage: places.py <phot_point.npz> <lists.npz> <out.json> <catalogue dirs, comma separated> <rows json> [<rows json> ...]     rows json: {"rows": [{"video_row": n}, ...]}
Each exposure gives the nearest point source above 8 sigma within 0.3 arcsec of the VIDEO place + J shift + local frame offset (rescue.py, frame). Epoch 2026.95."""
import glob, json, sys
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
import pyarrow.parquet as pq
sys.path.insert(0, str(Path(__file__).resolve().parent)); from motion import xy
C0, D0 = 35.5, -4.85; pp, lz, out, dirs, *lists = sys.argv[1:]
P = np.load(pp); A, vid = P["pairs"], P["vid"].astype(int); f129 = np.load(lz)["f129"]; rows = [r["video_row"] for f in lists for r in json.load(open(f))["rows"]]
new = xy(A[:, 16], A[:, 17]) + np.nan_to_num(A[:, 8:10]); d, i = cKDTree(f129[:, :2]).query(new); v = f129[i, :2] - new; ref = (d < .7) & (A[:, 4] > 19) & (A[:, 4] < 22.5) & (np.hypot(*A[:, 8:10].T) < .15)
k = np.array([int(np.where(vid == r)[0][0]) for r in rows]); Q = new[k] + np.median(v[ref][cKDTree(new[ref]).query(new[k], k=25)[1]], 1); got = {r: [] for r in rows}
for p in sorted({Path(f).name: f for d_ in dirs.split(",") for f in glob.glob(d_ + "/r0140001*_f129.parquet")}.values()):
    a, e, f, s, x = (c.to_numpy(zero_copy_only=False) for c in pq.read_table(p, columns=["ra_psf", "dec_psf", "psf_flux", "psf_flux_err", "is_extended"]).columns); g = np.isfinite(a) & np.isfinite(e) & (f > 8 * s) & ~x.astype(bool); a, e = a[g], e[g]
    if len(a) < 9: continue
    X = xy(a, e); q = np.where(((Q > X.min(0)) & (Q < X.max(0))).all(1))[0]
    if not len(q): continue
    d, i = cKDTree(X).query(Q[q])
    for n, r_, j in zip(q, d, i):
        if r_ < .3: got[rows[n]].append((float(a[j]), float(e[j])))
def name(ra, de):
    t = np.floor(ra / 15 * 360000) / 100; s = np.floor(abs(de) * 36000) / 10; return f"J{int(t // 3600):02d}{int(t % 3600 // 60):02d}{t % 60:05.2f}{'-' if de < 0 else '+'}{int(s // 3600):02d}{int(s % 3600 // 60):02d}{s % 60:04.1f}"
o = {}
for r in rows:
    z = np.array(got[r]); m = np.median(z, 0); sc = np.hypot((z[:, 0] - m[0]) * np.cos(np.radians(m[1])), z[:, 1] - m[1]) * 3600; o[str(r)] = dict(name=name(*m), ra=round(float(m[0]), 6), dec=round(float(m[1]), 6), exposures=len(z), largest_scatter_arcsec=round(float(sc.max()), 3))
json.dump(o, open(out, "w"), indent=1); print(json.dumps(o, indent=0))
