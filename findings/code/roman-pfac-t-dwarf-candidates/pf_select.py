"""Stage 1 of the PFAC T-dwarf rule (pf/PLAN.md with amendments A1-A8, pf/rule.json). Prints COUNTS only (cut flow and
pass rates); the passing sources are written to <out_csv> for stage 2 and not printed.

Q5 chi2 is recomputed from the detections with the error model (A2). Pass rates of Q4 and Q5 are measured on all sources
passing Q2+Q3 (no colour cut), by F158 magnitude and number of F158 visits, and written to <passrates.csv>.

Usage: python -I pf_select.py pf/sources.parquet pf/merged pf/calib.json pf/rule.json <out_csv> <passrates.csv>
"""
import glob, json, os, sys
import numpy as np, pandas as pd
from scipy.stats import chi2 as chi2d

src, mdir, calf, rulef, outf, prf = sys.argv[1:7]
R, C = json.load(open(rulef)), json.load(open(calf))
mod = C["model"]
S = pd.read_parquet(src)
S = S[S.grid5].copy()
snr = {b: S[f"f_{b}"] / S[f"e2_{b}"] for b in ["f087", "f106", "f129", "f158", "f184"]}

q2 = (S.n_f158 >= R["nvis_min_f158"]) & (S.nd_f158 >= R["ndate_min_f158"]) & (S.n_f129 >= 1) & (S.n_f184 >= 1)
q3 = (snr["f129"] >= R["snr_min"]["f129"]) & (snr["f158"] >= R["snr_min"]["f158"]) & (snr["f184"] >= R["snr_min"]["f184"])
lo, hi = R["r50_range"]
q4 = (S.r50_158 >= lo) & ((S.m_f158 >= R["r50_upper_only_brighter_than_f158"]) | (S.r50_158 <= hi))

# Q5 with the error model, from the detections of the sources that pass Q2+Q3
base = S[q2 & q3]
need = set(zip(base.cell, base.sid))
pmin = pd.Series(1.0, index=S.index)
key = pd.Series(S.index, index=pd.MultiIndex.from_arrays([S.cell, S.sid]))
for cell in sorted(base.cell.unique()):
    det = pd.read_parquet(os.path.join(mdir, cell + "_det.parquet"))
    ids = set(base.sid[base.cell == cell])
    det = det[det.sid.isin(ids) & det["filter"].isin(["f129", "f158", "f184"])]
    for b, g in det.groupby("filter"):
        m = mod[b]
        sig2 = (m["k"] * g.ec) ** 2 + (m["floor"] * g.fc.clip(lower=0)) ** 2
        w = 1 / sig2
        mu = (g.fc * w).groupby(g.sid).sum() / w.groupby(g.sid).sum()
        c2 = ((g.fc - mu.loc[g.sid].values) ** 2 * w).groupby(g.sid).sum()
        n = g.groupby("sid").size()
        p = pd.Series(np.where(n >= 2, chi2d.sf(c2, (n - 1).clip(lower=1)), 1.0), index=n.index)
        idx = key.loc[[(cell, s) for s in p.index]].values
        pmin.loc[idx] = np.minimum(pmin.loc[idx].values, p.values)
S["p_const"] = pmin
q5 = S.p_const >= R["chi2_p_min"]

c = {}
c["c129_158"] = S.m_f129 - S.m_f158
c["c158_184"] = S.m_f158 - S.m_f184
c["c106_129"] = S.m_f106 - S.m_f129
c["c087_129"] = S.m_f087 - S.m_f129
det106 = snr["f106"] >= R["det_snr"]
det087 = snr["f087"] >= R["det_snr"]
c1 = c["c129_158"] <= R["c129_158_max"]
c2 = c["c158_184"] <= R["c158_184_max"]
c3 = ~det106 | (c["c106_129"] >= R["c106_129_min"])
c4 = ~det087 | (c["c087_129"] >= R["c087_129_min"])
flow = [("five-band area, deduplicated", pd.Series(True, index=S.index)), ("Q2 multi-visit", q2), ("Q3 S/N>=10 x3", q3),
        ("Q4 size", q4), ("Q5 constancy", q5), ("C1 F129-F158", c1), ("C2 F158-F184", c2), ("C3 F106-F129", c3),
        ("C4 F087-F129", c4)]
cum = pd.Series(True, index=S.index)
print("cut flow (cumulative counts):")
for name, m in flow:
    cum &= m.fillna(False)
    print(f"  {name:32s} {int(cum.sum()):8d}")
st1 = S[cum].copy()
for k, v in c.items():
    st1[k] = v[cum]
for b in snr:
    st1[f"snr_{b}"] = snr[b][cum]
st1.to_csv(outf, index=False)
print(f"stage-1 passes written to {outf} (not printed): {len(st1)}; of which F087 detected {int(det087[cum].sum())}, "
      f"F106 detected {int(det106[cum].sum())}")

# pass rates of Q4 and Q5 on Q2+Q3 sources (no colours), by F158 magnitude and F158 visits
B = S[q2 & q3].copy()
B["q4"], B["q5"] = q4[B.index], q5[B.index]
B["mbin"] = pd.cut(B.m_f158, [15, 22, 23, 24, 25, 26, 27, 30])
B["nbin"] = pd.cut(B.n_f158, [1, 5, 10, 20, 60])
pr = B.groupby(["mbin", "nbin"], observed=True).agg(n=("q4", "size"), q4=("q4", "mean"), q5=("q5", "mean"))
pr.to_csv(prf)
print("pass rates on Q2+Q3 sources by F158 magnitude:")
print(B.groupby("mbin", observed=True).agg(n=("q4", "size"), q4=("q4", "mean"), q5=("q5", "mean")).round(3).to_string())
pt = B[(B.r50_158 >= 0.10) & (B.r50_158 <= 0.15) & (B.m_f158 < 24)]
print(f"point-source locus (r50 0.10-0.15, F158 < 24): n={len(pt)}, Q5 pass {pt.q5.mean():.3f}")
print(f"all Q2+Q3: n={len(B)}, Q4 pass {B.q4.mean():.3f}, Q5 pass {B.q5.mean():.3f}")
