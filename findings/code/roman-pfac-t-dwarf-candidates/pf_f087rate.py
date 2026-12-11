"""How often the F087 rule removes a stage-2 source that passes everything else (steelman, 2026-12-11): this is the
empirical risk carried by the tier-C candidates, which have no F087 pixels. Also lists the F087-only failures (near
misses) with their size. Reads pf/stage2.csv (automatic stage 2), pf/stage1.csv (r50) and pf/stage2_visual.csv.
Usage: python -I pf_f087rate.py pf/stage2.csv pf/stage1.csv pf/candidates_final.csv"""
import re, sys
import numpy as np, pandas as pd
S = pd.read_csv(sys.argv[1]); S1 = pd.read_csv(sys.argv[2]); F = pd.read_csv(sys.argv[3])
S1["name"] = S1.cell + "_" + S1.sid.astype(str)
S = S.merge(S1[["name", "r50_158"]], on="name", how="left")
reasons = S.reasons.fillna("").str.strip().str.rstrip(";").str.strip()
only087 = reasons.map(lambda s: bool(s) and all(re.match(r"F087-F129 [-0-9.]+ \((measured|lower limit)\) < ", p.strip()) for p in s.split(";") if p.strip()))
has087 = S.c087_129_kind.isin(["measured", "lower limit"])
ok_else = (reasons == "") | only087
base = S[ok_else & has087]; fail = base[only087[base.index]]
print(f"stage-2 sources that pass every automatic stage-2 condition except possibly the F087 rule, and have F087 pixels: {len(base)}")
print(f"  of these, removed by the F087 rule alone: {len(fail)} ({len(fail) / len(base):.0%}); "
      f"binomial 95% interval {np.round([__import__('scipy').stats.beta.ppf(0.025, len(fail), len(base) - len(fail) + 1), __import__('scipy').stats.beta.ppf(0.975, len(fail) + 1, len(base) - len(fail))], 2).tolist()}")
print(f"  (the denominator includes 37y68_1154 and 42y63_5271, which pass the colours but were vetoed on the stamps)")
tc = F[F.tier == "C"]
print(f"tier C (no F087 pixels): {len(tc)}; expected number that the F087 rule would have removed, at this rate: {len(tc) * len(fail) / len(base):.2f}")
print("F087-only failures (near misses):")
for r in fail.sort_values("c087_129", ascending=False).itertuples():
    print(f"  {r.name}: F087-F129 {r.c087_129:.2f} ({r.c087_129_kind}, F087 S/N {r.snr_f087:.1f}); F129 {r.m_f129:.2f}, F158 {r.m_f158:.2f}; "
          f"C1 {r.c129_158:+.2f}, C2 {r.c158_184:+.2f}, F106-F129 {r.c106_129:.2f}; catalogue r50 {r.r50_158:.3f}\"")
