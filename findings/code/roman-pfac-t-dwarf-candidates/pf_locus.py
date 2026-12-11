"""Check the Roman colour zero-points against the SpeX M-dwarf standards: bright point sources (median F158 r50 0.10-0.15",
F158 < 23, S/N >= 50 in F129/F158/F184 and >= 20 in F087/F106, >= 2 F158 dates) with F087 - F106 inside the M1-M8
template range. Template F106-F129, F129-F158, F158-F184 are interpolated in F087-F106; the median residual per colour is
the offset (pre-declared: an offset > 0.03 mag is applied to the box, in pf/PLAN.md amendment A4). Also reports the offsets
with F106-F129 as the anchor instead, as a check on the anchor choice.
Caveat: at F158 18-23 and b = +31 deg these M dwarfs are 0.3-4 kpc away and partly metal-poor, so part of any offset can be
astrophysical rather than calibration.

Usage: python -I pf_locus.py pf/sources.parquet pf/templates.csv
"""
import sys
import numpy as np, pandas as pd

S = pd.read_parquet(sys.argv[1])
T = pd.read_csv(sys.argv[2])
T = T[T.spt.str[0] == "M"].sort_values("F087-F106")
snr = lambda b: S[f"f_{b}"] / S[f"e_{b}"]  # raw catalogue errors (the error-model floor caps S/N near 40)
sel = (S.grid5 & (S.r50_158 >= 0.10) & (S.r50_158 <= 0.15) & (S.m_f158 < 23) & (S.nd_f158 >= 2)
       & (snr("f129") >= 50) & (snr("f158") >= 50) & (snr("f184") >= 50) & (snr("f087") >= 20) & (snr("f106") >= 20))
X = S[sel].copy()
X["c1"] = X.m_f087 - X.m_f106
X["c2"] = X.m_f106 - X.m_f129
X["c3"] = X.m_f129 - X.m_f158
X["c4"] = X.m_f158 - X.m_f184
print(f"bright point sources: {len(X)}; with F087-F106 in M1-M8 range: ", end="")
lo, hi = T[T.spt == "M1"]["F087-F106"].item(), T[T.spt == "M8"]["F087-F106"].item()
M = X[(X.c1 >= lo) & (X.c1 <= hi)]
print(len(M))
for anchor, acol, tcols in (("F087-F106", "c1", [("c2", "F106-F129"), ("c3", "F129-F158"), ("c4", "F158-F184")]),):
    for c, tc in tcols:
        pred = np.interp(M[acol], T[anchor], T[tc])
        r = M[c] - pred
        print(f"anchor {anchor}: {tc} offset (data - template) median {np.median(r):+.4f} (bootstrap s.e. {np.std([np.median(np.random.default_rng(i).choice(r, len(r))) for i in range(300)]):.4f}), 1.48 MAD {1.4826 * np.median(np.abs(r - np.median(r))):.3f}, n {len(r)}")
# anchor on F106-F129 (M4-M9 range where it rises monotonically)
T2 = T.sort_values("F106-F129")
lo2, hi2 = 0.20, 0.47
M2 = X[(X.c2 >= lo2) & (X.c2 <= hi2)]
for c, tc in (("c1", "F087-F106"), ("c3", "F129-F158"), ("c4", "F158-F184")):
    tt = pd.read_csv(sys.argv[2])
    tt = tt[tt.spt.isin(["M4", "M5", "M6", "M7", "M8", "M9"])].sort_values("F106-F129")
    pred = np.interp(M2.c2, tt["F106-F129"], tt[tc])
    r = M2[c] - pred
    print(f"anchor F106-F129 (M4-M9): {tc} offset median {np.median(r):+.3f}, 1.48 MAD {1.4826 * np.median(np.abs(r - np.median(r))):.3f}, n {len(r)}")
# locus in bins of F087-F106 for the record
M = M.assign(bin=pd.cut(M.c1, np.arange(0.2, 1.31, 0.1)))
print(M.groupby("bin", observed=True)[["c2", "c3", "c4"]].median().round(3).to_string())
print(T[["spt", "F087-F106", "F106-F129", "F129-F158", "F158-F184"]].round(2).to_string(index=False))
