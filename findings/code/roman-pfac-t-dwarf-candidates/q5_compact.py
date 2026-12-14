"""Fraction of compact sources removed by the constancy cut (Q5), by F158 magnitude. Q5 is recomputed exactly as in
pf_select.py (error model of calib.json; smallest chi-square probability of F129, F158, F184 >= chi2_p_min).
Usage: python -I q5_compact.py pf/sources.parquet pf/merged12 pf/calib.json pf/rule.json > q5_compact.txt"""
import sys, os, json
import numpy as np, pandas as pd
from scipy.stats import chi2 as chi2d

src, mdir, calf, rulef = sys.argv[1:5]
R, mod = json.load(open(rulef)), json.load(open(calf))["model"]
S = pd.read_parquet(src)
S = S[S.grid5].copy()
snr = {b: S[f"f_{b}"] / S[f"e2_{b}"] for b in ["f129", "f158", "f184"]}
q2 = (S.n_f158 >= R["nvis_min_f158"]) & (S.nd_f158 >= R["ndate_min_f158"]) & (S.n_f129 >= 1) & (S.n_f184 >= 1)
q3 = (snr["f129"] >= R["snr_min"]["f129"]) & (snr["f158"] >= R["snr_min"]["f158"]) & (snr["f184"] >= R["snr_min"]["f184"])
base = S[q2 & q3]
pmin = pd.Series(1.0, index=S.index)
key = pd.Series(S.index, index=pd.MultiIndex.from_arrays([S.cell, S.sid]))
for cell in sorted(base.cell.unique()):
    det = pd.read_parquet(os.path.join(mdir, cell + "_det.parquet"))
    det = det[det.sid.isin(set(base.sid[base.cell == cell])) & det["filter"].isin(["f129", "f158", "f184"])]
    for b, g in det.groupby("filter"):
        m = mod[b]
        w = 1 / ((m["k"] * g.ec) ** 2 + (m["floor"] * g.fc.clip(lower=0)) ** 2)
        mu = (g.fc * w).groupby(g.sid).sum() / w.groupby(g.sid).sum()
        c2 = ((g.fc - mu.loc[g.sid].values) ** 2 * w).groupby(g.sid).sum()
        n = g.groupby("sid").size()
        p = pd.Series(np.where(n >= 2, chi2d.sf(c2, (n - 1).clip(lower=1)), 1.0), index=n.index)
        idx = key.loc[[(cell, s) for s in p.index]].values
        pmin.loc[idx] = np.minimum(pmin.loc[idx].values, p.values)
B = S[q2 & q3].copy()
B["q5"] = pmin[B.index] >= R["chi2_p_min"]
print(f"all Q2+Q3 sources: n={len(B)}, Q5 pass {B.q5.mean():.3f}   (select.txt gives the same number)")
lo, hi = 0.10, 0.15
print(f"compact = F158 half-light radius {lo:.2f}-{hi:.2f} arcsec (the point-source locus of select.txt); sources passing Q2+Q3")
for a in (21, 22, 23, 24):
    x = B[(B.r50_158 >= lo) & (B.r50_158 <= hi) & (B.m_f158 >= a) & (B.m_f158 < a + 1)]
    print(f"compact F158 {a}-{a + 1}: n={len(x)}, removed by Q5 {1 - x.q5.mean():.3f}")
x = B[(B.r50_158 >= lo) & (B.r50_158 <= hi) & (B.m_f158 < 24)]
print(f"compact F158 < 24: n={len(x)}, Q5 pass {x.q5.mean():.3f}")
