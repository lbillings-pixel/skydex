"""Calibration of the S9 contamination limits (pf/PLAN.md amendment S9) on the pseudo-targets: how many of the F129 21-23
pseudo-targets have every available program's synthetic F129 and F158 / catalogue flux inside 0.75-1.40, and which do not.
Reads pf/spec311/ctrl_synth.csv (tools/pf_spec_controls.py).
Usage: python -I pf_spec_s9.py > pf/spec311/s9_limits.txt"""
import numpy as np, pandas as pd

LO, HI = 0.75, 1.40
S = pd.read_csv("pf/spec311/ctrl_synth.csv")
S = S[(S.F129 >= 21) & S.band.isin(["f129", "f158"])]
P = S.pivot_table(index="name", columns=["roll", "band"], values="ratio")
ok = (((P >= LO) & (P <= HI)) | P.isna()).all(axis=1)
print(f"pseudo-targets F129 21-23: {int(ok.sum())} of {len(ok)} inside {LO}-{HI} in F129 and F158 of every available program")
for name, row in P[~ok].iterrows():
    print(f"  outside: {name} " + " ".join(f"{rl} {b} {v:.2f}" for (rl, b), v in row.items() if np.isfinite(v)))
