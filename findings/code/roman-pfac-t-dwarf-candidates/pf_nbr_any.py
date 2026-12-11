"""Veto (b) in ANY band (advisor review 2026-12-11): a neighbour within 0.5" whose flux in some band is >= 0.5x the
candidate's flux in that band (candidate: forced photometry; neighbour: catalogue mean). The first implementation
compared F158 only, so a neighbour without F158 flux never triggered.
Usage: python -I pf_nbr_any.py pf/sources.parquet <survivors.csv name,ra,dec> <prefix>_bands.csv"""
import sys
import numpy as np, pandas as pd
B = ["f087", "f106", "f129", "f158", "f184"]
S = pd.read_parquet(sys.argv[1], columns=["ra", "dec"] + [f"f_{b}" for b in B] + [f"e_{b}" for b in B])
C = pd.read_csv(sys.argv[2]); F = pd.read_csv(sys.argv[3])
for r in C.itertuples():
    d = np.hypot((S.ra - r.ra) * np.cos(np.radians(r.dec)), S.dec - r.dec) * 3600
    nb = S[(d > 0.1) & (d < 0.5)].assign(sep=d[(d > 0.1) & (d < 0.5)])
    if not len(nb):
        continue
    fc = F[F.name == r.name].set_index("filter").flux
    out = []
    for _, n in nb.iterrows():
        ratios = {b: n[f"f_{b}"] / fc[b] for b in B if b in fc.index and np.isfinite(n[f"f_{b}"]) and fc[b] > 0}
        veto = any(v >= 0.5 for v in ratios.values())
        out.append(f"{n.sep:.2f}\" " + ",".join(f"{b}:{v:.2f}" for b, v in ratios.items()) + (" -> VETO b" if veto else ""))
    print(r.name, " | ".join(out))
