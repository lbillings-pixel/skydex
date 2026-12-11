"""Contamination control for the stage-1 colour box (pf/PLAN.md, A8): how often do real non-T sources, made as faint as the
sources at risk and given the field's noise, land in the box?

Seeds: sources in the five-band area with >= 2 F158 dates and raw catalogue S/N >= 50 in F129, F158 and F184 (their
measured fluxes in all five bands taken as true; a band without a detection stays undetected), split into compact
(0.08" <= r50 <= 0.17") and extended (r50 > 0.17"). Each seed is scaled to an F129 magnitude drawn from the sources at risk
(Q2+Q3+Q4+Q5 passes, from pf_select's population, given here as pf/sources.parquet + rule), noise is drawn per band from a
real source at the same magnitude (as tools/pf_recall.py), and the stage-1 colour cuts C1-C4 and S/N cuts are applied.
Seeds already inside the box at high S/N are excluded from the seed set (they would be candidates, not contaminants) and
counted.

Usage: python -I pf_contam.py pf/sources.parquet pf/rule.json <nrep>
"""
import json, sys
import numpy as np, pandas as pd

S = pd.read_parquet(sys.argv[1])
R = json.load(open(sys.argv[2]))
nrep = int(sys.argv[3])
rng = np.random.default_rng(1084)
B = ["f087", "f106", "f129", "f158", "f184"]
S = S[S.grid5]
pools = {}
for b in B:
    x = S[(S[f"f_{b}"] > 0) & np.isfinite(S[f"e2_{b}"])]
    o = np.argsort(x[f"m_{b}"].values)
    pools[b] = (x[f"m_{b}"].values[o], (x[f"e2_{b}"] / x[f"f_{b}"]).values[o])


def relerr(b, m):
    mm, re = pools[b]
    lo, hi = np.searchsorted(mm, m - 0.125), np.searchsorted(mm, m + 0.125)
    out = np.full(len(m), np.inf)
    ok = (hi - lo) >= 20
    out[ok] = re[(lo[ok] + (rng.random(ok.sum()) * (hi[ok] - lo[ok])).astype(int))]
    return out


def box(mag, snr):
    det = {b: snr[b] >= R["det_snr"] for b in B}
    ok = (snr["f129"] >= R["snr_min"]["f129"]) & (snr["f158"] >= R["snr_min"]["f158"]) & (snr["f184"] >= R["snr_min"]["f184"])
    ok &= (mag["f129"] - mag["f158"] <= R["c129_158_max"]) & (mag["f158"] - mag["f184"] <= R["c158_184_max"])
    ok &= ~det["f106"] | (mag["f106"] - mag["f129"] >= R["c106_129_min"])
    ok &= ~det["f087"] | (mag["f087"] - mag["f129"] >= R["c087_129_min"])
    return ok


raw = lambda b: S[f"f_{b}"] / S[f"e_{b}"]
seed = S[(S.nd_f158 >= 2) & (raw("f129") >= 50) & (raw("f158") >= 50) & (raw("f184") >= 50)]
# sources at risk: Q2+Q3 (colour-blind) F129 magnitudes
snr2 = lambda b: S[f"f_{b}"] / S[f"e2_{b}"]
risk = S[(S.n_f158 >= 2) & (S.nd_f158 >= 2) & (S.n_f129 >= 1) & (S.n_f184 >= 1) & (snr2("f129") >= 10) & (snr2("f158") >= 10) & (snr2("f184") >= 10)]
m129_risk = risk.m_f129.dropna().values
for name, sd in (("compact", seed[(seed.r50_158 >= 0.08) & (seed.r50_158 <= 0.17)]), ("extended", seed[seed.r50_158 > 0.17])):
    tm = {b: sd[f"m_{b}"].values for b in B}
    inbox0 = box(tm, {b: np.where(np.isfinite(tm[b]), 1e3, 0) for b in B})
    sd = sd[~inbox0]
    tm = {b: sd[f"m_{b}"].values for b in B}
    hits, tot = 0, 0
    for _ in range(nrep):
        target = rng.choice(m129_risk, len(sd))
        shift = target - tm["f129"]
        mag, snr = {}, {}
        for b in B:
            mt = tm[b] + shift
            have = np.isfinite(mt)
            re = relerr(b, np.where(have, mt, 99))
            f = 10 ** (-0.4 * (np.where(have, mt, 99) - 31.4))
            fm = f * (1 + rng.normal(0, 1, len(sd)) * np.where(np.isfinite(re), re, 0))
            snr[b] = np.where(have & np.isfinite(re), fm / (f * np.where(np.isfinite(re), re, 1)), 0.0)
            mag[b] = np.where(fm > 0, 31.4 - 2.5 * np.log10(np.clip(fm, 1e-12, None)), 99.0)
        h = box(mag, snr)
        hits += h.sum()
        tot += len(sd)
    p = hits / tot
    print(f"{name}: seeds {len(sd)} (+{int(inbox0.sum())} already in the box at high S/N, excluded); leak probability "
          f"per source {p:.2e} ({hits} of {tot} trials)")
    rk = risk[(risk.r50_158 >= 0.08) & (risk.r50_158 <= 0.17)] if name == "compact" else risk[risk.r50_158 > 0.17]
    print(f"   x {name} sources at risk (Q2+Q3, n = {len(rk)}): expected false entries ~ {p * len(rk):.1f} "
          f"(if the at-risk population had the seeds' colours; faint galaxies are bluer/higher-z than these seeds)")
