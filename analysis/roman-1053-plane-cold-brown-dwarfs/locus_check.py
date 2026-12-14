"""Diagnostic (reported, not used to select; amendment A5 froze Stage A): per searched cell, the stellar F129-F184 locus from
two-pass pairs (S/N >= 20 both bands, point-like, no neighbour, both passes): median c, the fraction with c < -0.40 (K1) in
pass A, and how the cells holding Stage B survivors rank. Also the clustering of survivors by region (Poisson tail).

Veto-leak estimate: in the survivor cells, sources at F129 19-21 passing D1, D2, Q1, Q2 in both passes with c < -0.55 in
both passes (as blue as a tier 2 candidate) are split by the F062 veto V1. Among normal-colour sources (c > 0 both passes)
at the same magnitudes, f = fraction that V1 cannot veto (no F062 detection within 0.3 arcsec, or F062 - F129 >= 4). If the
blue population were made of normal stars with wrong colours, the number leaking past V1 would be about
N_vetoed * f / (1 - f); compare with the survivors in those cells.

Usage: python -I locus_check.py <sel dir> <stageB csv> <out csv> <out json>
"""
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def main():
    sel, sb, out, outj = Path(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4]
    p = pd.read_parquet(sel / "pairs.parquet", columns=["cell", "c_A", "c_B", "sn129_A", "sn184_A", "sn184_B", "Q1_A", "Q2_A", "Q1_B", "Q2_B"])
    g = p[(p.sn129_A >= 20) & (p.sn184_A >= 20) & (p.sn184_B >= 20) & p.Q1_A & p.Q2_A & p.Q1_B & p.Q2_B]
    cell = g.groupby("cell").agg(n=("c_A", "size"), med_cA=("c_A", "median"), med_cB=("c_B", "median"),
                                 blue_frac_A=("c_A", lambda x: float(np.mean(x < -0.40))),
                                 blue_frac_both=("c_A", lambda x: 0.0)).reset_index()
    both = g.assign(b=(g.c_A < -0.40) & (g.c_B < -0.40)).groupby("cell").b.mean()
    cell["blue_frac_both"] = cell.cell.map(both)
    cell["region"] = cell.cell.str[:6]
    cell["rank_medcA_pct"] = cell.med_cA.rank(pct=True).round(3)
    cell["rank_blue_both_pct"] = cell.blue_frac_both.rank(pct=True).round(3)
    s = pd.read_csv(sb)
    surv = s[s.survives]
    cell["survivors"] = cell.cell.map(surv.cell.value_counts()).fillna(0).astype(int)
    cell.to_csv(out, index=False)  # unrounded: verify.py recomputes the median ratio from it
    # clustering: survivors per region vs searched cells per region
    calib = pd.read_csv(sel / "calib_cells.csv")
    searched = calib[calib.status.str.startswith("ok")].cell.str[:6].value_counts()
    n = len(surv)
    clus = {}
    for reg, k in surv.cell.str[:6].value_counts().items():
        lam = n * searched[reg] / searched.sum()
        tail = 1 - sum(math.exp(-lam) * lam ** j / math.factorial(j) for j in range(k))
        clus[reg] = {"survivors": int(k), "cells_searched": int(searched[reg]), "expected": round(lam, 2), "poisson_p_ge": round(tail, 4)}
    summ = {"cells": int(len(cell)), "survivor_cells": cell[cell.survivors > 0][["cell", "n", "med_cA", "blue_frac_both", "rank_medcA_pct", "rank_blue_both_pct"]].to_dict("records"),
            "all_cells_median_blue_frac_both": float(cell.blue_frac_both.median()),
            "clustering_by_region": clus}
    q = pd.read_parquet(sel / "pairs.parquet", columns=["cell", "m129_A", "c_A", "c_B", "D1_A", "D2_A", "Q1_A", "Q2_A", "D1_B", "D2_B",
                                                       "Q1_B", "Q2_B", "V1_A", "has062_A"])
    q = q[q.cell.isin(surv.cell) & q.m129_A.between(19, 21) & q.D1_A & q.D2_A & q.Q1_A & q.Q2_A & q.D1_B & q.D2_B & q.Q1_B & q.Q2_B & q.has062_A]
    blue = q[(q.c_A < -0.55) & (q.c_B < -0.55)]
    norm = q[(q.c_A > 0) & (q.c_B > 0)]
    f = float(norm.V1_A.mean())
    nv = int((~blue.V1_A).sum())
    summ["veto_leak"] = {"cells": sorted(set(surv.cell)), "blue_both_F129_19_21": int(len(blue)), "blue_vetoed_by_V1": nv,
                         "blue_not_vetoed": int(blue.V1_A.sum()), "normal_F129_19_21": int(len(norm)),
                         "f_normal_not_vetoable": round(f, 4), "expected_leak": round(nv * f / (1 - f), 2),
                         "survivors_in_cells": int(len(surv))}
    Path(outj).write_text(json.dumps(summ, indent=1, default=str))
    print(json.dumps(summ, indent=1, default=str))


if __name__ == "__main__":
    main()
