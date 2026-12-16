"""Diagnostic (not part of the prereg pipeline): how much do limits change if the era scale factors are re-derived
from each injected data set (uniform-factor approximation: g^2 = max(1, c5_j / n), fits unchanged)?
Same seeds as search_c, so injections are identical. 30 non-detected targets spanning n."""
import json, sys
from multiprocessing import Pool
import numpy as np, pandas as pd
sys.path.insert(0, ".")
import search_c as SC, search as S, dr4epoch as de
from analyse_stage1 import nbin, load
from analyse_stage2 import mlim

fin = json.load(open("out/final.json"))
T = {}
for k, v in fin["thresholds"].items():
    key, rng = k.split("_", 1); T[(key, eval(rng))] = v[0]
NB = [(20, 30), (30, 40), (40, 60), (60, 90), (90, 10 ** 6)]

def one(args):
    sid, m_host, plx = args
    d, sig, _ = S.prepare(f"data/ep/ep_{sid}.csv", 0.0)
    sig = SC.era_sigma(d, sig); n = len(d); W = 1 / sig ** 2
    rng = np.random.default_rng(int(sid % 2 ** 31))
    A5 = de.design5(d); base = A5 @ de.wls(A5, d.w.values, sig)[0]
    Ynull = base[:, None] + rng.normal(size=(n, SC.NNULL)) * sig[:, None]
    P, M = np.meshgrid(SC.PGRID_INJ, SC.MGRID_INJ, indexing="ij"); P, M = np.repeat(P.ravel(), SC.ND), np.repeat(M.ravel(), SC.ND)
    k = len(P); e = rng.uniform(0, 0.5, k); inc = np.rad2deg(np.arccos(rng.uniform(-1, 1, k)))
    Om, w = rng.uniform(0, 180, k), rng.uniform(0, 360, k); tp = rng.uniform(0, 1, k) * P / 365.25
    mtot = m_host + M / S.MJ_PER_MSUN; a = ((P / 365.25) ** 2 * mtot) ** (1 / 3); a0 = a * (M / S.MJ_PER_MSUN) / mtot * plx
    Y = np.column_stack([d.w.values + S.signal(d, *x) for x in zip(a0, P, e, inc, Om, w, tp)])
    c5 = S.chi2_many(A5, Y, W); cc = S.chi2_many(S.design_curv(d), Y, W); co, _ = S.orbit_search(d, Y, W)
    def stat(c5, co, cc, g2):
        c5, co, cc = c5 / g2, co / g2, cc / g2
        return (c5 - co) / np.maximum(co / (n - 12), 1), (c5 - cc) / np.maximum(cc / (n - 9), 1)
    so, sc = stat(c5, co, cc, 1.0)
    so2, sc2 = stat(c5, co, cc, np.maximum(1.0, c5 / n))
    i = next(j for j, (lo, hi) in enumerate(NB) if lo <= n < hi)
    To, Tc = T[("orb", NB[i])], T[("curv", NB[i])]
    out = {}
    for lab, (a_, b_) in (("stored", (so, sc)), ("rederived", (so2, sc2))):
        hit = (a_ >= To) | (b_ >= Tc)
        r = {}
        for p in (SC.PGRID_INJ[np.argmin(abs(SC.PGRID_INJ - 300))], SC.PGRID_INJ[np.argmin(abs(SC.PGRID_INJ - 1000))]):
            mg = np.unique(M[P == p]); c = np.array([hit[(P == p) & (M == m)].mean() for m in mg]); r[round(p)] = mlim(mg, c, 0.9)
        out[lab] = r
    return dict(source_id=sid, n=n, **{f"{l}_{p}": v for l, rr in out.items() for p, v in rr.items()})

if __name__ == "__main__":
    s = pd.read_csv("out/limits_summary.csv"); s = s[~s.detected & np.isfinite(s.M90_P300_MJ)].sort_values("n")
    pick = s.iloc[np.linspace(0, len(s) - 1, 30).astype(int)]
    tg = pd.read_csv("data/targets.csv", dtype={"source_id": "int64"}).set_index("source_id")
    jobs = [(int(x), float(tg.m_host[x]), float(tg.parallax[x])) for x in pick.source_id]
    with Pool(8) as pool: res = pool.map(one, jobs)
    r = pd.DataFrame(res); r.to_csv(sys.argv[1], index=False); print(r.round(2).to_string())
