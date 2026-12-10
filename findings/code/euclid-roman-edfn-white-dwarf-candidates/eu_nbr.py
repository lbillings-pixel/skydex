"""Close-neighbour check. For every target (eu_std2.targets) find the nearest Roman object at 0.8-2" that is brighter in
F146 (F184 if F146 is missing); compare the selection rate of targets with and without such a neighbour, and list the
neighbours of the 12 blue candidates. Usage: python -I eu_nbr.py <caldir> [...]"""
import sys, os, numpy as np, pandas as pd
from scipy.spatial import cKDTree
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eu_std2 import load, calib, rule, targets
tot = []
for cd in sys.argv[1:]:
    F = load(cd); k, fl, _ = calib(cd, F); F["sel"], F["seff"], _ = rule(F, k, fl); F = F[targets(F)].copy()
    R = pd.read_parquet(os.path.join(cd, "rom_objects.parquet"), columns=["rx", "ry", "m_f146", "m_f184"])
    R["m"] = R.m_f146.fillna(R.m_f184); F["m"] = F.m_f146.fillna(F.m_f184)
    t = cKDTree(np.c_[R.rx, R.ry]); best_sep = np.full(len(F), np.inf); best_dm = np.full(len(F), np.nan)
    for i, (x, y, m) in enumerate(zip(F.rx.values, F.ry.values, F.m.values)):
        for j in t.query_ball_point([x, y], 2.0):
            d = np.hypot(R.rx.values[j] - x, R.ry.values[j] - y)
            if d > 0.8 and R.m.values[j] < m and d < best_sep[i]: best_sep[i], best_dm[i] = d, m - R.m.values[j]  # closer Roman objects are split clusters of the target (real neighbours < 1" are excluded by the rule)
    F["nb_sep"], F["nb_dm"] = best_sep, best_dm; F["tile"] = cd
    F["blue12"] = F.sel & (F.mvis - F.mj < 0.5) & (F.mvis >= 21) & (F.mvis < 25.5); tot.append(F)
F = pd.concat(tot, ignore_index=True)
for cd in sys.argv[1:]:
    F[F.sel & (F.tile == cd)][["rid", "cid", "nb_sep", "nb_dm"]].to_csv(os.path.join(cd, "nbr_selected.csv"), index=False)
for lab, b in (("brighter Roman neighbour within 1.0-1.5\"", (F.nb_sep < 1.5)), ("brighter neighbour 1.5-2.0\"", (F.nb_sep >= 1.5) & (F.nb_sep < 2)), ("none within 2\"", ~(F.nb_sep < 2))):
    for vl, vh in ((17, 21), (21, 25.5)):
        v = b & (F.mvis >= vl) & (F.mvis < vh)
        print(f"{lab:42s} VIS {vl}-{vh}: targets {int(v.sum()):5d}  selected {int((v & F.sel).sum()):3d}  rate {(v & F.sel).sum() / max(v.sum(), 1):.4f}")
print("selected movers with a brighter Roman neighbour within 1.5\": " + str(int((F.sel & (F.nb_sep < 1.5)).sum())) + " of " + str(int(F.sel.sum())))
print("the 12 blue candidates:")
print(F[F.blue12].sort_values("mvis")[["tile", "mvis", "m", "rnn", "nb_sep", "nb_dm"]].round(2).to_string(index=False))
