"""Occurrence limits per cell (pre-registered: 95% UL = Poisson UL for k / sum c; k = 0 -> 3.0 / sum c), P vs N and
DA vs DAZ. Amendment 8: exposures multiplied by the per-cell vetting pass fraction (out/<tag>_inj_vet_cells.csv).
Amendment 9: k per cell from out/<tag>_vet_manual.csv -- 'in_cells_noDD' (DD-commented detections excluded, the
primary count) and 'in_cells' (DD counted in the cell of their dark-companion fit); rate-ratio test (two-sided,
conditional binomial) for every cell with a count.
Usage: python limits.py s40"""
import json
import re
import sys

import numpy as np
import pandas as pd
from scipy import stats

tag = sys.argv[1]
ex = pd.read_csv(f"out/{tag}_exposure.csv")
st = pd.read_csv(f"out/{tag}_stars.csv", dtype={"source_id": "int64"})
vm = pd.read_csv(f"out/{tag}_vet_manual.csv", dtype={"source_id": "int64"})
vt = pd.read_csv(f"out/{tag}_vetting.csv", dtype={"source_id": "int64"})
iv = pd.read_csv(f"out/{tag}_inj_vet_cells.csv")
ok = st[st.ok == True]
nP, nN = int(ok.polluted.astype(bool).sum()), int((~ok.polluted.astype(bool)).sum())
lo = lambda s: tuple(float(x) for x in re.findall(r"[\d.]+", s))[0]
ex["key"] = [(lo(a), lo(m)) for a, m in zip(ex.a_bin, ex.m_bin)]
iv["key"] = [(lo(a), lo(m)) for a, m in zip(iv.a_bin, iv.m_bin)]
ex = ex.merge(iv[["key", "pass_frac"]], on="key")
# amendment 11 (post hoc, red team round 1): a star that already has a detection cannot also yield a counted planet
# unless that detection is itself counted in a cell; its per-cell completeness is removed from the exposures
# (computed per variant below). Per-star completeness recomputed from its npz with the rule actually used.
res = json.load(open(f"out/{tag}_results.json"))
T_orb, T_curv = res["T_orb"], res["T_curv"]
abins_, mbins_ = [0.3, 1, 3, 10], [1, 4, 13, 80]


def star_c(sid):
    z = np.load(f"out/{tag}/{sid}.npz")
    k = slice(201, None)
    det = (z["dchi2_orb_rs"][k] > T_orb) | (z["dchi2_curv_rs"][k] > T_curv)
    d = pd.DataFrame(dict(a=z["inj_a"], mp=z["inj_mp"], det=det))
    d["key"] = [((float(abins_[i]), float(mbins_[j])) if 0 <= i < 3 and 0 <= j < 3 else None) for i, j in
                zip(np.searchsorted(abins_, d.a, side="right") - 1, np.searchsorted(mbins_, d.mp, side="right") - 1)]
    return d.dropna(subset=["key"]).groupby("key").det.mean()


vm0 = pd.read_csv(f"out/{tag}_vet_manual.csv", dtype={"source_id": "int64"})
c_det = {sid: star_c(sid) for sid in vm0.source_id}
pol_of = dict(zip(vm0.source_id, vm0.polluted.astype(bool)))
spt_of = dict(zip(vm0.source_id, vm0.SpT.astype(str)))
for g in ("P", "N", "DA", "DAZ"):
    ex[f"sum_c_{g}_raw"] = ex[f"sum_c_{g}"]
    ex[f"sum_c_{g}"] *= ex.pass_frac
# counts per cell
vm = vm.merge(vt[["source_id", "a_AU", "m_comp_MJ"]], on="source_id", how="left", suffixes=("", "_v"))
abins, mbins = [0.3, 1, 3, 10], [1, 4, 13, 80]


def cell_of(a, m):
    i, j = np.searchsorted(abins, a, side="right") - 1, np.searchsorted(mbins, m, side="right") - 1
    return (float(abins[i]), float(mbins[j])) if 0 <= i < 3 and 0 <= j < 3 else None


for col in ("in_cells_noDD", "in_cells"):
    for grp, sel in (("P", vm.polluted), ("N", ~vm.polluted)):
        cnt = {}
        for r in vm[sel & vm[col]].itertuples():
            c = cell_of(r.a_AU, r.m_MJ)
            cnt[c] = cnt.get(c, []) + [r.name]
        ex[f"k_{grp}_{col}"] = [len(cnt.get(k, [])) for k in ex.key]
        ex[f"who_{grp}_{col}"] = [";".join(cnt.get(k, [])) for k in ex.key]


def ul95(k):
    return 3.0 if k == 0 else 0.5 * stats.chi2.ppf(0.95, 2 * (k + 1))  # k = 0: 3.0 as pre-registered


def in_grp(sid, g):
    if g in ("P", "N"):
        return pol_of[sid] == (g == "P")
    da = spt_of[sid].startswith("DA")
    return da and (pol_of[sid] == (g == "DAZ"))


def exposure(g, counted):
    """sum c for group g with detected stars removed unless in `counted` (set of source ids)."""
    out = []
    for r in ex.itertuples():
        rm = sum(float(c_det[s].get(r.key, 0.0)) for s in c_det if in_grp(s, g) and s not in counted)
        out.append(getattr(r, f"sum_c_{g}") - rm * r.pass_frac)
    return np.array(out)


counted_noDD = set(vm[vm.in_cells_noDD].source_id)
counted_DD = set(vm[vm.in_cells].source_id)
for g in ("P", "N"):
    ex[f"sum_c_{g}_noDD"] = exposure(g, counted_noDD)
    ex[f"sum_c_{g}_withDD"] = exposure(g, counted_DD)
for g in ("DA", "DAZ"):
    ex[f"sum_c_{g}"] = exposure(g, counted_noDD)


def rr_p(kP, kN, eP, eN):
    n = kP + kN
    if n == 0:
        return np.nan
    f = eP / (eP + eN)
    return float(min(1.0, 2 * min(stats.binom.cdf(kP, n, f), stats.binom.sf(kP - 1, n, f))))


for col in ("in_cells_noDD", "in_cells"):
    sfx = "" if col == "in_cells_noDD" else "_withDD"
    eP, eN = ex[f"sum_c_P_{'noDD' if col == 'in_cells_noDD' else 'withDD'}"], ex[f"sum_c_N_{'noDD' if col == 'in_cells_noDD' else 'withDD'}"]
    ex[f"UL95_P{sfx}"] = [ul95(k) / s for k, s in zip(ex[f"k_P_{col}"], eP)]
    ex[f"UL95_N{sfx}"] = [ul95(k) / s for k, s in zip(ex[f"k_N_{col}"], eN)]
    ex[f"rr_p{sfx}"] = [rr_p(a, b, c, d) for a, b, c, d in zip(ex[f"k_P_{col}"], ex[f"k_N_{col}"], eP, eN)]
ex["UL95_DA"] = 3.0 / ex.sum_c_DA  # DA/DAZ: k = 0 assumed for DAZ* (none); DA counts not split (WDJ1842 is DA: UL is a bound)
ex["UL95_DAZ"] = 3.0 / ex.sum_c_DAZ
ex["mean_c_P"] = ex.sum_c_P_noDD / nP
ex["mean_c_N"] = ex.sum_c_N_noDD / nN
ex.drop(columns=["key"]).to_csv(f"out/{tag}_limits.csv", index=False)
pd.set_option("display.width", 300)
pd.set_option("display.max_colwidth", 80)
print(f"searched: P {nP}, N {nN}")
print(ex[["a_bin", "m_bin", "pass_frac", "mean_c_P", "mean_c_N", "k_P_in_cells_noDD", "k_N_in_cells_noDD", "UL95_P",
          "UL95_N", "rr_p", "k_N_in_cells", "UL95_N_withDD", "rr_p_withDD", "UL95_DAZ"]].round(4).to_string(index=False))
print(ex[["a_bin", "m_bin", "who_N_in_cells_noDD", "who_N_in_cells", "who_P_in_cells"]].to_string(index=False))
json.dump(dict(n_P=nP, n_N=nN), open(f"out/{tag}_limits.json", "w"))
