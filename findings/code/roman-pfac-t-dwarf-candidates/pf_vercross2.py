"""Diagnostics for pf_vercross.py: (1) version offset vs magnitude per band; (2) cell-to-cell zero-point spread among
overlaps WITHIN each version group (median dm per cell pair, MAD over pairs), compact S/N > 30 sources within 0.1".
Usage: python -I pf_vercross2.py pf/footers.csv pf/merged pf/cells5.txt"""
import sys, os
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
foot, mdir, cellf = sys.argv[1:4]
cells = open(cellf).read().split()
F = pd.read_csv(foot); F = F[F.skycell.isin(cells)]
old = F[F.nrows > 0].groupby("skycell").romancal.apply(lambda s: not s.astype(str).str.startswith("1.2").any())  # cells are single-version among non-empty catalogues
BANDS = ["f087", "f106", "f129", "f158", "f184"]
S = pd.concat([pd.read_parquet(os.path.join(mdir, c + ".parquet")).query("r50_158 < 0.15").assign(old=bool(old[c]))
               for c in cells], ignore_index=True)
def xyz(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]
X = xyz(S.ra.values, S.dec.values)
pairs = cKDTree(X).query_pairs(np.radians(0.1 / 3600), output_type="ndarray")
pairs = pairs[S.cell.values[pairs[:, 0]] != S.cell.values[pairs[:, 1]]]
a, b = S.iloc[pairs[:, 0]].reset_index(drop=True), S.iloc[pairs[:, 1]].reset_index(drop=True)
# orient: cross-version pairs as old - new
flip = (~a.old.values) & b.old.values
a2 = a.where(~pd.Series(flip)[:, None] if False else ~np.repeat(flip[:, None], a.shape[1], 1), b)
b2 = b.where(~np.repeat(flip[:, None], b.shape[1], 1), a)
kind = np.where(a2.old & ~b2.old, "old-new", np.where(a2.old & b2.old, "old-old", np.where(~a2.old & ~b2.old, "new-new", "?")))
print(f"cross-cell pairs: {pd.Series(kind).value_counts().to_dict()}")
for bd in BANDS:
    fa, ea, fb, eb = a2[f"f_{bd}"], a2[f"e_{bd}"], b2[f"f_{bd}"], b2[f"e_{bd}"]
    g = ((fa / ea > 30) & (fb / eb > 30)).values
    dm = -2.5 * np.log10(fa / fb).values
    m = 31.4 - 2.5 * np.log10(fb.values.clip(1e-9))
    line = [bd]
    for k in ("new-new", "old-old", "old-new"):
        sel = g & (kind == k)
        q = pd.DataFrame(dict(ca=a2.cell[sel], cb=b2.cell[sel], dm=dm[sel])).groupby(["ca", "cb"]).dm.median()
        q = q[pd.DataFrame(dict(ca=a2.cell[sel], cb=b2.cell[sel])).groupby(["ca", "cb"]).size() >= 10]
        line.append(f"{k}: med {q.median():+.3f} MAD-over-pairs {1.4826 * (q - q.median()).abs().median():.3f} ({len(q)} pairs)")
    print("  " + " | ".join(line))
    sel = g & (kind == "old-new")
    bins = np.arange(17, 25.1, 1.0)
    idx = np.digitize(m[sel], bins)
    print("     old-new vs m: " + " ".join(f"{bins[i-1]:.0f}-{bins[i]:.0f}:{np.median(dm[sel][idx == i]):+.3f}(n{(idx == i).sum()})"
                                    for i in range(1, len(bins)) if (idx == i).sum() >= 20))
