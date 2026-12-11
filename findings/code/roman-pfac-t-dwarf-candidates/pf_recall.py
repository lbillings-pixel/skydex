"""Recall of the frozen PFAC T-dwarf rule (stage 1, catalogue level) and the expected number of T dwarfs passing it.

Simulated T dwarfs: every FIELD-class library spectrum T0-T9 (pf/library_colours.csv) placed at F129 = 22.0 ... 28.0
(step 0.25). For each band, the measurement error is drawn from a REAL source of the five-band area at the same magnitude
(+-0.125 mag; its inflated error e2 as a fraction of flux), so the coverage mix of the field is reproduced; a band counts
as detected if the drawn S/N >= DET_SNR, and only detected bands enter the colour cuts (a missing row is no information).
Morphology, artefact and variability vetoes are not simulated (their effect on real point sources is quoted separately).
Expected counts: Kirkpatrick 2021 densities x Aganze 2022 disk model (as tools/pf_expect.py) x recall(F129, subtype).

Usage: python -I pf_recall.py pf/sources.parquet pf/library_colours.csv pf/templates.csv <rule.json> <area_deg2> <out.csv>
       [<passrates.csv> <point-source Q5 pass rate at F158 < 24>]   (A2 fold: recall x Q4 x Q5 at the true F158;
       Q4 = 1 and Q5 = the point-locus rate at F158 < 24, the measured all-source rates by F158 bin fainter)
"""
import json, sys
import numpy as np, pandas as pd

src, libf, tplf, rulef, area, outf = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], float(sys.argv[5]), sys.argv[6]
R = json.load(open(rulef))
FOLD = None
if len(sys.argv) > 8:  # A2: Q4/Q5 pass rates measured by pf_select.py, folded in by true F158
    _P = pd.read_csv(sys.argv[7])
    _P["lo"] = _P.mbin.str.extract(r"\((\d+),").astype(float)[0]
    _P["hi"] = _P.mbin.str.extract(r", (\d+)\]").astype(float)[0]
    _G = _P.groupby(["lo", "hi"]).apply(lambda g: pd.Series(dict(q4=np.average(g.q4, weights=g.n), q5=np.average(g.q5, weights=g.n)))).reset_index()
    _Q5PT = float(sys.argv[8])
    def FOLD(m158):
        if m158 < 24.0:
            return _Q5PT
        g = _G[(_G.lo < m158) & (m158 <= _G.hi)]
        return float(g.q4.iloc[0] * g.q5.iloc[0]) if len(g) else float(_G.q4.iloc[-1] * _G.q5.iloc[-1])
    print("A2 fold: Q4 x Q5 by F158 bin:", _G.round(3).to_dict("records"), "; point sources at F158 < 24: Q5", _Q5PT)
OFF = R.get("a4_offsets", {"F106-F129": 0.0, "F087-F106": 0.0, "F129-F158": 0.0, "F158-F184": 0.0})
BANDS = ["f087", "f106", "f129", "f158", "f184"]
rng = np.random.default_rng(20261210)
S = pd.read_parquet(src)
S = S[S.grid5]
pools = {}
for b in BANDS:
    x = S[(S[f"f_{b}"] > 0) & np.isfinite(S[f"e2_{b}"])]
    pools[b] = (x[f"m_{b}"].values, (x[f"e2_{b}"] / x[f"f_{b}"]).values)
    o = np.argsort(pools[b][0])
    pools[b] = (pools[b][0][o], pools[b][1][o])


def draw_relerr(b, m, n):
    mm, re = pools[b]
    lo, hi = np.searchsorted(mm, m - 0.125), np.searchsorted(mm, m + 0.125)
    if hi - lo < 20:  # fainter than any real detection in this band: undetectable
        return np.full(n, np.inf)
    return re[rng.integers(lo, hi, n)]


def passes(mag, snr):
    """mag, snr: dict band -> arrays (measured). Stage-1 rule from rule.json."""
    det = {b: snr[b] >= R["det_snr"] for b in BANDS}
    ok = (snr["f129"] >= R["snr_min"]["f129"]) & (snr["f158"] >= R["snr_min"]["f158"]) & (snr["f184"] >= R["snr_min"]["f184"])
    ok &= (mag["f129"] - mag["f158"]) <= R["c129_158_max"]
    ok &= (mag["f158"] - mag["f184"]) <= R["c158_184_max"]
    ok &= ~det["f106"] | ((mag["f106"] - mag["f129"]) >= R["c106_129_min"])
    ok &= ~det["f087"] | ((mag["f087"] - mag["f129"]) >= R["c087_129_min"])
    return ok


L = pd.read_csv(libf)
L = L[(L.cls == "field") & (L.sptnum >= 30)].dropna(subset=["F087-F106", "F106-F129", "F129-F158", "F158-F184"])
NREP = 20
rows = []
for m129 in np.arange(22.0, 28.01, 0.25):
    for _, r in L.iterrows():
        # A4: the data's colours = template + measured offset (the box is shifted by the same offsets)
        true = {"f129": m129, "f106": m129 + r["F106-F129"] + OFF["F106-F129"], "f158": m129 - r["F129-F158"] - OFF["F129-F158"]}
        true["f087"] = true["f106"] + r["F087-F106"] + OFF["F087-F106"]
        true["f184"] = true["f158"] - r["F158-F184"] - OFF["F158-F184"]
        mag, snr = {}, {}
        for b in BANDS:
            re = draw_relerr(b, true[b], NREP)
            f = 10 ** (-0.4 * (true[b] - 31.4))
            fm = f + rng.normal(0, 1, NREP) * f * np.where(np.isfinite(re), re, 0)
            s = np.where(np.isfinite(re), fm / (f * re), 0.0)
            mag[b] = np.where(fm > 0, 31.4 - 2.5 * np.log10(np.clip(fm, 1e-9, None)), 99.0)
            snr[b] = s
        rows.append(dict(m129=m129, spt=r["spt"], sptnum=r["sptnum"], recall=float(passes(mag, snr).mean()) * (FOLD(true["f158"]) if FOLD else 1.0)))
D = pd.DataFrame(rows)
D["sub"] = np.floor(D.sptnum).astype(int)
rec = D.groupby(["sub", "m129"]).recall.mean().unstack("m129")
rec.to_csv(outf)
print("recall by integer subtype (rows T0..T9) and F129:")
print(rec.loc[:, [c for c in rec.columns if abs((c * 4) % 2) < 1e-9]].round(2).to_string())

# expected counts with recall
KIRK = {30: 0.24, 31: 0.24, 32: 0.44, 33: 0.27, 34: 0.47, 35: 1.18, 36: 1.45, 37: 1.52, 38: 3.54, 39: 1.86}
T = pd.read_csv(tplf)
T["sub"] = T.sptnum.astype(int)
ra, dec = R["centre"]
a, d = np.radians(ra), np.radians(dec)
v = np.array([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])
M = np.array([[-0.0548755604, -0.8734370902, -0.4838350155], [0.4941094279, -0.4448296300, 0.7469822445],
              [-0.8676661490, -0.1980763734, 0.4559837762]])
g = M @ v
l, b = np.arctan2(g[1], g[0]), np.arcsin(g[2])
omega = area * (np.pi / 180) ** 2


def nu(r, H, thick):
    x, y = 8300.0 - r * np.cos(b) * np.cos(l), -r * np.cos(b) * np.sin(l)
    Rg, Z = np.hypot(x, y), np.abs(r * np.sin(b) + 27.0)
    return (np.exp(-Z / H) * np.exp(-(Rg - 8300) / 2600) / np.exp(-27 / H)
            + thick * np.exp(-Z / 900) * np.exp(-(Rg - 8300) / 3600) / np.exp(-27 / 900))


out = []
rr = np.linspace(1, 20000, 20000)
for sub, dens in KIRK.items():
    if sub not in rec.index:
        continue
    M129 = float(T.loc[T["sub"] == sub, "M_F129"].iloc[0])
    row = dict(spt=f"T{sub - 30}", M_F129=M129)
    # A9: absolute flux scale of the romancal 1.2.0 data uncertain by up to 0.25 mag -> data magnitude = true + dM
    for dM in (0.0, -0.25, 0.25):
        m = M129 + dM + 5 * np.log10(rr / 10)
        rc = np.interp(m, rec.columns.values.astype(float), rec.loc[sub].values, left=rec.loc[sub].values[0], right=0)
        if dM == 0.0:
            recall = rc
        for H in (119.0, 175.0, 324.0):
            for th in (0.0, 0.05, 0.12):  # PLAN.md A6
                key = f"N_H{int(H)}_thk{int(th * 100)}" + ("" if dM == 0.0 else f"_dM{dM:+.2f}")
                row[key] = dens * 1e-3 * omega * np.trapezoid(nu(rr, H, th) * rr ** 2 * rc, rr)
    w = nu(rr, 175.0, 0.12) * rr ** 2 * recall
    row["d_median_pc"] = float(rr[np.searchsorted(np.cumsum(w) / w.sum(), 0.5)]) if w.sum() > 0 else np.nan
    out.append(row)
E = pd.DataFrame(out)
print(E[[c for c in E.columns if "_dM" not in c]].round(3).to_string(index=False))
for grp, lo, hi in (("T0-T3", 0, 4), ("T4-T9", 4, 10)):
    x = E[E.spt.isin([f"T{i}" for i in range(lo, hi)])]
    c0 = [c for c in E.columns if c.startswith("N_H") and "_dM" not in c]
    call = [c for c in E.columns if c.startswith("N_H")]
    print(f"{grp}: expected passing stage 1 = {x['N_H175_thk12'].sum():.2f} (H 119-324 pc, thick 0-12%: "
          f"{x[c0].sum().min():.2f} - {x[c0].sum().max():.2f}; with the flux scale +-0.25 mag (A9): "
          f"{x[call].sum().min():.2f} - {x[call].sum().max():.2f})")
