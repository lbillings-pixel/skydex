"""Star vs galaxy by size for the stage-2 survivors (advisor review 2026-12-11; post-selection characterisation, not a
cut of the frozen rule). For sources with >= 2 F158 visits on >= 2 dates, the median F158 r50 histogram in each F158
bin has a stellar ridge at r50 ~ 0.12" on a broad galaxy distribution. The galaxy component under the ridge is
interpolated linearly from the flanking bins (r50 0.09-0.10 and 0.15-0.16); P(point | r50, m) = ridge excess / total in
the candidate's r50 bin. Also: the fraction of survivors inside the ridge window vs the fraction of ALL sources at the
same magnitudes (what a galaxy-dominated sample would give).

Usage: python -I pf_size.py pf/sources.parquet <survivors.csv with name,ra,dec> pf/stage1.csv pf/stage1_edgefix.csv
"""
import sys
import numpy as np, pandas as pd

S = pd.read_parquet(sys.argv[1], columns=["ra", "dec", "m_f158", "r50_158", "n_f158", "nd_f158"])
S = S[(S.n_f158 >= 2) & (S.nd_f158 >= 2) & np.isfinite(S.r50_158) & np.isfinite(S.m_f158)]
C = pd.read_csv(sys.argv[2])
S1 = pd.read_csv(sys.argv[3])
C = C.merge(S1[["ra", "dec", "r50_158", "m_f158"]], on=["ra", "dec"], how="left")
W = (0.115, 0.135)  # ridge window
edges = np.round(np.arange(0.05, 0.40001, 0.005), 3)


def model(lo, hi):
    x = S[(S.m_f158 >= lo) & (S.m_f158 < hi)].r50_158.values
    h, _ = np.histogram(x, edges)
    c = 0.5 * (edges[1:] + edges[:-1])
    fl = ((c >= 0.09) & (c < 0.10)) | ((c >= 0.15) & (c < 0.16))
    p = np.polyfit(c[fl], h[fl], 1)
    gal = np.clip(np.polyval(p, c), 0, None)
    ridge = (c >= W[0]) & (c < W[1])
    exc = np.where(ridge, np.clip(h - gal, 0, None), 0)
    frac_win = ((x >= W[0]) & (x < W[1])).mean()
    return c, h, gal, exc, frac_win, len(x)


rows = []
for r in C.itertuples():
    lo = np.floor(r.m_f158 * 2) / 2
    c, h, gal, exc, fw, n = model(lo, lo + 0.5)
    i = np.clip(np.searchsorted(edges, r.r50_158) - 1, 0, len(c) - 1)
    pst = exc[i] / h[i] if h[i] > 0 else np.nan
    rows.append(dict(name=r.name, m_f158=round(r.m_f158, 2), r50=round(r.r50_158, 3), in_ridge=W[0] <= r.r50_158 < W[1],
                     P_point=round(float(pst), 2), frac_all_in_ridge=round(fw, 3), ridge_star_frac=round(exc.sum() / max(h[(c >= W[0]) & (c < W[1])].sum(), 1), 2)))
R = pd.DataFrame(rows).sort_values("m_f158")
print(R.to_string(index=False))
k = int(R.in_ridge.sum())
exp = R.frac_all_in_ridge.sum()
print(f"\nsurvivors inside the ridge window {W}: {k} of {len(R)}; if they were drawn like ALL sources at their magnitudes: "
      f"{exp:.1f} expected (Poisson P(>= {k}) = {1 - __import__('scipy.stats', fromlist=['poisson']).poisson.cdf(k - 1, exp):.1e})")
for lo, hi in ((0, 25.0), (25.0, 25.5), (25.5, 30)):
    x = R[(R.m_f158 >= lo) & (R.m_f158 < hi)]
    print(f"  F158 {lo}-{hi}: {len(x)} survivors, {int(x.in_ridge.sum())} in the ridge, median P_point {x.P_point.median():.2f}")
R.to_csv("pf/size_survivors.csv", index=False)
