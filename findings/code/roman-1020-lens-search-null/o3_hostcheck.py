"""Injection recall at arc >= 16.6 over all injections and over hosts that do not pass by themselves, rounds 2 and 3;
repeated (cell, k) in the round-3 view list. (Was run inline first; output o3/r3_hostcheck.txt.) Usage: python -I o3_hostcheck.py"""
import pandas as pd
L = pd.read_csv("o3/r3view_list.csv"); print("repeated (cell,k) in o3/r3view_list.csv:", int(L.duplicated(["cell", "k"]).sum()))
for pre in ("o3/final", "o3/r3"):
    R = pd.read_csv(pre + "_real.csv"); I = pd.read_csv(pre + "_inj.csv")
    h = I.merge(R[["cell", "k", "arc"]].rename(columns={"arc": "host_arc"}), on=["cell", "k"]); s = h[h.host_arc < 16.6]
    print(pre, "inj", len(h), "host passes", int((h.host_arc >= 16.6).sum()), "recall all", round((h.arc >= 16.6).mean(), 3), "recall host<16.6", round((s.arc >= 16.6).mean(), 3), "n", len(s))
    for lo, hi in ((22, 23.5), (23.5, 25.5)):
        t = s[(s.m158_arc >= lo) & (s.m158_arc < hi)]; print("   ", lo, hi, round((t.arc >= 16.6).mean(), 3), len(t))
