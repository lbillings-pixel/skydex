"""Phase E: completeness of the full selection for a cold companion, against F146, per ring, and the mass limits.

C(m, ring) = A_eff/A_ring x S1(m, ring) x (1 - f_S2(m)) x S56(m, stratum) x (1 - 0.03 [V0]).
  S1: Monte Carlo at 300 random positions per ring (all positions, unmasked): for each covering F146 exposure x
      detector, detection with p_det(m, ring, on Vega's detector) from the leave-one-out recovery (recovery_f146.csv);
      pass if ndet >= 3, ndet/ncov >= 0.5 and the detected exposures held Vega on >= 2 distinct detectors.
  f_S2: Gaia-based fail fraction (s2_fail.csv) where n_gaia >= 50; for F146 21-23.3 two cases, 'optimistic' (Gaia
      value 0.125 at 21-22, carried to 23.3) and 'pessimistic' (all-groups fail fraction, galaxy-dominated).
  S56: s5_mc.csv (bluest colour case, with chance veto).
  A_eff/A_ring: areas.csv (masks and F087/F062 coverage >= 8).
Rings: 3-5, 5-7.5, 7.5-10 arcmin. F146 grid 16.5-23.3. Limits: the faintest F146 where C >= 0.5 and >= 0.9 of the
unmasked area (i.e. C / (A_eff/A_ring)), converted to Teff and mass with masslim.py (ATMO 2020 CEQ / NEQ weak /
NEQ strong, Bobcat; 0.45 and 0.70 Gyr), with F146 - J = 1.77 and, separately, the model's own value.

Usage: uv run --no-sync python tools/completeness.py data/groups outputs/phaseB outputs/phaseD data/ext
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, __file__.rsplit("tools", 1)[0] + "tools")
from footprints import EPOCH, vega_at  # noqa: E402
from masslim import DM, MJUP, at_age, atmo, bobcat  # noqa: E402
from s5_mc import footprint_paths, pdet, pdet_table  # noqa: E402

RINGS = [(3, 5), (5, 7.5), (7.5, 10)]
NPOS = 300
GRID = np.round(np.arange(16.5, 23.31, 0.1), 2)


def s1_mc(rng, feet, onv, vdet, tab, a, b):
    P = []
    while len(P) < NPOS:
        r = np.sqrt(rng.uniform(a * a, b * b)) * 60
        th = rng.uniform(0, 2 * np.pi)
        p = (r * np.sin(th), r * np.cos(th))
        cov = np.array([pa.contains_point(p) for pa in feet])
        if cov.sum() >= 3:
            P.append((np.hypot(*p) / 60, np.where(cov)[0]))
    out = []
    for m in GRID:
        ok = 0
        for rr, idx in P:
            pd_ = np.where(onv[idx], pdet(tab, np.full(len(idx), m), rr, True), pdet(tab, np.full(len(idx), m), rr, False))
            det = rng.uniform(size=len(idx)) < pd_
            n = det.sum()
            ok += (n >= 3) and (n / len(idx) >= 0.5) and (len(set(vdet[idx][det])) >= 2)
        out.append(ok / NPOS)
    return np.array(out)


def mass_at(ext, mc_csv, F146, mode):
    col = pd.read_csv(mc_csv)
    col = col[col.logg == 4.5]
    rows = []
    models = {f"ATMO_{c}": (atmo(ext, c), c) for c in ("CEQ", "NEQ_weak", "NEQ_strong")}
    models["Bobcat"] = (bobcat(ext), "CEQ")
    for name, (m, chem) in models.items():
        cc = col[col.chem == chem].sort_values("teff")
        for age in (0.45, 0.70):
            t = at_age(m, age)
            t = t[np.isfinite(t.MJ)].sort_values("MJ")
            c146 = 1.77
            for _ in range(3 if mode == "model" else 1):
                MJ = F146 - c146 - DM
                teff = np.interp(MJ, t.MJ, t.teff)
                if mode == "model":
                    c146 = np.interp(teff, cc.teff, cc.F146_minus_JMKOvega)
            MJ = F146 - c146 - DM
            rows.append(dict(model=name, age=age, teff=np.interp(MJ, t.MJ, t.teff),
                             mass_mjup=np.exp(np.interp(MJ, t.MJ, np.log(t.mass))) / MJUP))
    return pd.DataFrame(rows)


def main():
    gdir, phaseb, out, ext = sys.argv[1:5]
    rng = np.random.default_rng(146)
    vra, vdec = vega_at(EPOCH)
    foot = pd.read_csv(os.path.join(gdir, "foot_f146.csv"))
    feet = footprint_paths(foot, vra, vdec)
    onv = foot.on_vega_det.values.astype(bool)
    vdet = foot.vega_det.astype(str).values
    tab = pdet_table(phaseb, "f146")
    s2 = pd.read_csv(os.path.join(out, "s2_fail.csv"))
    s2["lo"] = s2.mbin.str.extract(r"\(([\d.]+),").astype(float)
    s56 = pd.read_csv(os.path.join(out, "s5_mc.csv"))
    s56 = s56[s56.colour == "bluest"]
    areas = pd.read_csv(os.path.join(out, "areas.csv")).set_index("stratum")
    rows = []
    for a, b in RINGS:
        s1 = s1_mc(rng, feet, onv, vdet, tab, a, b)
        stratum = "3-5" if b <= 5 else "5-10"
        af = areas.loc[stratum, "effective_arcmin2"] / areas.loc[stratum, "annulus_arcmin2"]
        sub56 = s56[s56.stratum == stratum].sort_values("F146")
        for m, p1 in zip(GRID, s1):
            g = s2[(s2.lo <= m) & (s2.lo + 1 > m)]
            gaia_ok = len(g) and g.n_gaia.fillna(0).iloc[0] >= 50
            f_opt = g.fail_gaia.iloc[0] if gaia_ok else 0.125
            f_pes = g.fail_gaia.iloc[0] if gaia_ok else (g.fail_all.iloc[0] if len(g) else 0.4)
            p56 = np.interp(m, sub56.F146, sub56.pass_with_chance_veto)
            base = p1 * p56 * 0.97
            rows.append(dict(ring=f"{a}-{b}", F146=m, S1=round(p1, 3), S56=round(p56, 3),
                             C_unmasked_opt=round(base * (1 - f_opt), 3), C_unmasked_pes=round(base * (1 - f_pes), 3),
                             area_frac=round(af, 3)))
    C = pd.DataFrame(rows)
    C.to_csv(os.path.join(out, "completeness.csv"), index=False)
    L = ["completeness of the unmasked area (S1 x S2 x S5/S6 x V0), optimistic/pessimistic S2 at F146 > 21:"]
    piv = C[C.F146.isin(np.round(np.arange(16.5, 23.31, 0.5), 2)) | (C.F146 == 23.3)].pivot_table(
        index="F146", columns="ring", values=["S1", "C_unmasked_opt", "C_unmasked_pes"])
    L.append(piv.round(3).to_string())
    lim = []
    for ring, g in C.groupby("ring"):
        for case in ("opt", "pes"):
            for level in (0.5, 0.9):
                ok = g[g[f"C_unmasked_{case}"] >= level]
                f = ok.F146.max() if len(ok) else np.nan
                lim.append(dict(ring=ring, s2_case=case, level=level, F146_lim=f, area_frac=g.area_frac.iloc[0]))
    Lm = pd.DataFrame(lim)
    mrows = []
    for _, r in Lm.iterrows():
        if not np.isfinite(r.F146_lim):
            continue
        cap = min(r.F146_lim, 23.3)
        for mode in ("1.77", "model"):
            mm = mass_at(ext, os.path.join(phaseb, "model_colours.csv"), cap, mode)
            for age in (0.45, 0.70):
                s = mm[mm.age == age]
                mrows.append(dict(ring=r.ring, s2_case=r.s2_case, level=r.level, F146_lim=cap, c146=mode, age=age,
                                  teff_min=round(s.teff.min()), teff_max=round(s.teff.max()),
                                  mass_min=round(s.mass_mjup.min(), 1), mass_max=round(s.mass_mjup.max(), 1)))
    MM = pd.DataFrame(mrows)
    MM.to_csv(os.path.join(out, "limits.csv"), index=False)
    L.append("\nF146 reached at 50% / 90% completeness (of the unmasked area) per ring, capped at the faint-tier limit "
             "23.3:\n" + Lm.to_string(index=False))
    L.append("\nmass and Teff at those limits (range over ATMO CEQ/NEQ weak/NEQ strong and Bobcat):\n"
             + MM.to_string(index=False))
    txt = "\n".join(L)
    open(os.path.join(out, "completeness.txt"), "w", encoding="utf-8").write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
