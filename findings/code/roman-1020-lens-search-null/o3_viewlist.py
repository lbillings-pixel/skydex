"""Blind view list for a scored round: kept reals with arc >= CUT plus about 10% passing injections, shuffled.

Usage: python -I o3_viewlist.py <prefix> <out_prefix> [extra_reals.csv]
Writes <out_prefix>_list.csv (view_id, cell, k, iid: the sheet input; do not read it before grading) and
<out_prefix>_key.csv (same rows plus kind and score columns, for unblinding). Round 2 used the same rule (379 reals + 40 inj).
extra_reals.csv: optional cell,k rows to add as reals (e.g. never-viewed passers from a rescore).
"""
import sys, numpy as np, pandas as pd
CUT, FRAC = 16.6, 0.10
pre, out = sys.argv[1], sys.argv[2]
R, I = pd.read_csv(pre + "_real.csv"), pd.read_csv(pre + "_inj.csv")
R = R[(R.veto.fillna("") == "") & (R.arc >= CUT)][["cell", "k", "arc", "score"]].assign(iid="", kind="real")
if len(sys.argv) > 3:
    E = pd.read_csv(sys.argv[3]); R = pd.concat([R, E[["cell", "k"]].assign(iid="", kind="real_extra")])
rng = np.random.default_rng(20261211)
# deviation from round 2 (2026-12-10): injections only on hosts that do not themselves pass (otherwise the same galaxy can
# appear twice, once with an added arc; the first round-3 list had 10 repeats), and at most one injection per host
H = pd.read_csv(pre + "_real.csv")[["cell", "k", "arc"]].rename(columns={"arc": "host_arc"})
Ip = I[I.arc >= CUT].merge(H, on=["cell", "k"]); Ip = Ip[Ip.host_arc < CUT]
Ip = Ip.iloc[rng.permutation(len(Ip))].drop_duplicates(["cell", "k"]).sort_values("iid").reset_index(drop=True)
n_inj = min(len(Ip), int(round(FRAC * len(R))))
Ip = Ip.iloc[rng.choice(len(Ip), n_inj, replace=False)][["cell", "k", "iid", "arc", "score"]].assign(kind="inj")
L = pd.concat([R, Ip], ignore_index=True).iloc[rng.permutation(len(R) + n_inj)].reset_index(drop=True)
L.insert(0, "view_id", [f"w{i:03d}" for i in range(len(L))])
assert not L.duplicated(["cell", "k"]).any(), "repeated host in view list"
L[["view_id", "cell", "k", "iid"]].to_csv(out + "_list.csv", index=False); L.to_csv(out + "_key.csv", index=False)
print("view list:", len(L), "panels =", len(R), "reals +", n_inj, "injections (of", int((I.arc >= CUT).sum()), "passing of", len(I), ")")
