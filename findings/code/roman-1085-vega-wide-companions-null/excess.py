"""Excess test of amendment 2 B3: for each tier and primary stratum, P(X >= N_z) with X ~ Bin(N_z + N_c, p),
p = P_z / (P_z + P_c), where N are colour-stage survivor counts (before V0) and P the colour-free parent counts.

Usage: uv run --no-sync python tools/excess.py outputs/phaseD
"""
import os
import sys

import pandas as pd
from scipy.stats import binom


def main():
    out = sys.argv[1]
    P = pd.read_csv(os.path.join(out, "parent_counts.csv")).set_index("stratum")
    Sp = pd.read_csv(os.path.join(out, "survivors_primary.csv"))
    Sc = pd.read_csv(os.path.join(out, "survivors_control.csv"))
    rows = []
    for tier in ("bright", "faint", "secondary"):
        nc = int((Sc.list == tier).sum())
        for z, (a, b) in (("3-5", (3, 5)), ("5-10", (5, 10))):
            nz = int(((Sp.list == tier) & (Sp.r_arcmin >= a) & (Sp.r_arcmin < b)).sum())
            pz, pc = P.loc[z, tier], P.loc["10-15", tier]
            p = pz / (pz + pc)
            n = nz + nc
            rows.append(dict(tier=tier, stratum=z, N_z=nz, N_control=nc, parent_z=pz, parent_control=pc,
                             expected_z=round(nc * pz / pc, 2), p_binom=round(p, 4),
                             P_ge=round(binom.sf(nz - 1, n, p), 4) if n > 0 else 1.0,
                             excess=bool(n > 0 and binom.sf(nz - 1, n, p) < 0.01)))
    R = pd.DataFrame(rows)
    R.to_csv(os.path.join(out, "excess.csv"), index=False)
    print(R.to_string(index=False))
    open(os.path.join(out, "excess.txt"), "w", encoding="utf-8").write(R.to_string(index=False) + "\n")


if __name__ == "__main__":
    main()
