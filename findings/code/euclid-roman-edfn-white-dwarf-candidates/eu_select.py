"""Apply the fixed high-motion rule (eu/PLAN.md Amendment 2) to an eu_hpm.py output. Usage: python -I eu_select.py <hpm.parquet> [more ...]"""
import sys, numpy as np, pandas as pd
def select(O):
    dJ = O.m_f146 - O.mj; dH = O.m_f184 - O.mh
    flux = np.where(np.isfinite(dJ), dJ.abs() < 1, dH.abs() < 1)
    pt = (O.plp > 0.5) | (O.visfrac < 0.2)
    return O[(O.n_win >= 5) & (O.span_yr >= 1.0) & (O.dvE < 0.1) & (O.dispE >= 0.3) & pt & flux & (O.rn >= 5) & (O.rnights >= 2)]
if __name__ == "__main__":
    for f in sys.argv[1:]:
        O = pd.read_parquet(f); S = select(O)
        print(f"{f}: tracks {len(O)} -> selected {len(S)}")
