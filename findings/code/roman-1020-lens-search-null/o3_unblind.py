"""Unblind a graded view list: merge grades with the key, report eye recall on injections and list graded reals.

Usage: python -I o3_unblind.py <grades_full.csv> <view_key.csv> <inj.csv> <targets.csv> <out.csv>
"""
import sys, pandas as pd
gp, kp, ip, tp, op = sys.argv[1:6]
G, K, I = pd.read_csv(gp), pd.read_csv(kp), pd.read_csv(ip)
M = K.merge(G, on="view_id", how="left"); assert M.grade.notna().all() and len(M) == len(G)
M["kind"] = M.kind.where(M.kind != "real_extra", "real")
print(pd.crosstab(M.kind, M.grade))
inj = M[M.kind == "inj"].merge(I[["iid", "theta_e", "m158_arc", "beta_frac"]], on="iid")
ab = inj.grade.isin(["A", "B"])
print(f"eye recall (A/B) on viewed injections: {int(ab.sum())}/{len(inj)} = {ab.mean():.2f}; A only {int((inj.grade == 'A').sum())}")
for lo, hi in ((22, 23.5), (23.5, 25.5)):
    s = inj[(inj.m158_arc >= lo) & (inj.m158_arc < hi)]; print(f"   arc mag {lo}-{hi}: {int(s.grade.isin(['A', 'B']).sum())}/{len(s)}")
print("A grades: injections", int((inj.grade == "A").sum()), "| reals", int(((M.kind == "real") & (M.grade == "A")).sum()))
T = pd.read_csv(tp, usecols=lambda c: c in ("k", "ra", "dec", "m158", "c087_158")).astype({"k": str})
R = M[(M.kind == "real") & M.grade.isin(["A", "B", "C"])].astype({"k": str}).merge(T, on="k", how="left")
R = R.sort_values(["grade", "arc"], ascending=[True, False]); R.to_csv(op, index=False)
cols = [c for c in ("view_id", "grade", "cell", "k", "ra", "dec", "m158", "c087_158", "arc", "note") if c in R.columns]
print(R[R.grade.isin(["A", "B"])][cols].to_string(index=False))
print("real C:", int((R.grade == "C").sum()))
