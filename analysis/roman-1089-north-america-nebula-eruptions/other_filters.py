"""Are the listed stars also in Roman's F184 and F106 catalogues? (real star or a fault of the F213 images). Control: unchanged tier A stars, same count per K bin.
usage: other_filters.py <list_main.csv> <states.parquet> <dir with f213, f184, f106> <appeared.csv> <out csv>"""
import sys, glob, numpy as np, pandas as pd
from pathlib import Path
from scipy.spatial import cKDTree
M, X, ap = pd.read_csv(sys.argv[1]), pd.read_parquet(sys.argv[2]), pd.read_csv(sys.argv[4]).set_index("id")
C0 = np.cos(np.radians(44.3)); xy = lambda r, d: np.c_[np.asarray(r) * C0 * 3600, np.asarray(d) * 3600]
rng = np.random.default_rng(1089); q = X[(X.t1 == "A") & (X.st1 == 0) & (X.st2 == 0) & (X.y < 18)]; ctl = []
for v in M.k26[M.k26 < 18]:
    s = q[(q.y - v).abs() < .1]; ctl.append(s.sample(1, random_state=int(rng.integers(1 << 30))))
c = pd.concat(ctl).assign(kind="control", tier="A", k26=lambda t: t.y); c["id"] = [f"C{i}" for i in range(len(c))]
T = pd.concat([M[["id", "ra", "dec", "kind", "tier", "k26"]], c[["id", "ra", "dec", "kind", "tier", "k26"]]], ignore_index=True); tr = cKDTree(xy(T.ra, T.dec)); P = xy(T.ra, T.dec)
for b in ("f213", "f184", "f106"):
    cov, hit, sep = np.zeros(len(T), int), np.zeros(len(T), int), np.full(len(T), np.nan)
    for f in sorted(glob.glob(f"{sys.argv[3]}/{b}/r01*.parquet")):
        t = pd.read_parquet(f, columns=["ra", "dec", "psf_flux", "psf_flux_err"]); t = t[np.isfinite(t.ra + t.dec)]; m = 5 / 3600
        i = np.where((T.ra > t.ra.min() + m) & (T.ra < t.ra.max() - m) & (T.dec > t.dec.min() + m) & (T.dec < t.dec.max() - m))[0]
        if not len(i): continue
        k = cKDTree(xy(t.ra, t.dec)); n = np.array([len(z) for z in k.query_ball_point(P[i], 25.)]); g = n > 0; i = i[g]           # covered = the catalogue has sources within 25 arcsec (the detector is rotated in the box)
        if not len(i): continue
        d, _ = k.query(P[i]); cov[i] += 1; hit[i] += d < .6; sep[i] = np.fmin(sep[i], d)
    T[b + "_n"], T[b + "_hit"], T[b + "_sep"] = cov, hit, sep.round(3)
T.to_csv(sys.argv[5], index=False); T["group"] = np.where(T.kind == "appeared", np.where(T.id.map(ap.seen_before).fillna("") == "", "appeared, seen nowhere before", "appeared, other"), T.kind)
for b in ("f213", "f184", "f106"):
    z = T[T[b + "_n"] > 0]; print(b, "found in at least one exposure:"); print(z.assign(ok=z[b + "_hit"] > 0).groupby(["group", "tier"]).ok.agg(["sum", "size"]).to_string())
z = T[T.group.str.startswith("appeared")]; print(z.drop(columns=["kind", "group"]).round(4).to_string(index=False))
