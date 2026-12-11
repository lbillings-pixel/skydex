"""Photometric offset between romancal versions from the same sources measured in overlapping skycells, one processed
with romancal 1.0.x and one with 1.2.0 (cells are single-version). Compact (r50 < 0.15"), S/N > 30 in the band in both,
matched within 0.1". Prints per band the median m(1.0.x) - m(1.2.0), robust scatter, n, and n of cell pairs, plus
the median over cell pairs (so one big overlap does not dominate).

Usage: python -I pf_vercross.py pf/footers.csv pf/merged pf/cells5.txt
"""
import sys, os
import numpy as np, pandas as pd
from scipy.spatial import cKDTree

foot, mdir, cellf = sys.argv[1:4]
cells = open(cellf).read().split()
F = pd.read_csv(foot)
F = F[F.skycell.isin(cells)]
old = F[F.nrows > 0].groupby("skycell").romancal.apply(lambda s: not s.astype(str).str.startswith("1.2").any())  # cells are single-version among non-empty catalogues
BANDS = ["f087", "f106", "f129", "f158", "f184"]
S = []
for c in cells:
    s = pd.read_parquet(os.path.join(mdir, c + ".parquet"))
    s = s[s.r50_158 < 0.15]
    S.append(s.assign(old=bool(old[c])))
S = pd.concat(S, ignore_index=True)


def xyz(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]


A, B = S[S.old].reset_index(drop=True), S[~S.old].reset_index(drop=True)
print(f"compact sources: {len(A)} in {int(old.sum())} romancal-1.0.x cells, {len(B)} in {int((~old).sum())} 1.2.0 cells")
t = cKDTree(xyz(B.ra.values, B.dec.values))
d, j = t.query(xyz(A.ra.values, A.dec.values), distance_upper_bound=np.radians(0.1 / 3600))
ok = np.isfinite(d)
P = pd.concat([A[ok].reset_index(drop=True).add_prefix("a_"), B.iloc[j[ok]].reset_index(drop=True).add_prefix("b_")], axis=1)
print(f"matched pairs within 0.1\": {len(P)} over {P.groupby(['a_cell', 'b_cell']).ngroups} cell pairs")
for b in BANDS:
    fa, ea, fb, eb = P[f"a_f_{b}"], P[f"a_e_{b}"], P[f"b_f_{b}"], P[f"b_e_{b}"]
    g = (fa / ea > 30) & (fb / eb > 30)
    if g.sum() < 10:
        print(f"  {b}: too few ({int(g.sum())})")
        continue
    dm = -2.5 * np.log10(fa[g] / fb[g])
    q = P[g].assign(dm=dm.values).groupby(["a_cell", "b_cell"]).dm.median()
    med = float(np.median(dm))
    print(f"  {b}: m(1.0.x) - m(1.2.0) = {med:+.4f}, robust scatter {1.4826 * np.median(np.abs(dm - med)):.4f}, "
          f"n {int(g.sum())}; over {len(q)} cell pairs: median {q.median():+.4f}, spread (MAD) {1.4826 * (q - q.median()).abs().median():.4f}")
