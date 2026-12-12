"""Phase B3: convert Roman F146 limits at Vega's distance into Teff and mass, with two model families.

F146(AB) -> MKO J (Vega) with the empirical colour F146 - J = 1.77 (T8-T9 median from reach.py; assumed for Y dwarfs).
M_J = J - 5 log10(d/10 pc), d = 1000/130.23 pc.
Models (both at solar metallicity):
  * ATMO 2020 (Phillips et al. 2020), evolutionary tracks with MKO J and W2: CEQ, NEQ_weak, NEQ_strong.
  * Sonora Bobcat (Marley et al. 2021): evolution table (mass, age, Teff, log g) + flux table (MKO J, W2 at 10 pc,
    log mJy; zero points MKO J 1560 Jy (Tokunaga & Vacca 2005), W2 171.787 Jy (Jarrett et al. 2011)).
For ages 0.40, 0.45, 0.70 Gyr: the mass and Teff at which M_J equals the limit (linear interpolation in log mass).
Also prints model J - W2 against empirical Y dwarfs (from reach.csv) as a sanity check of the model J band.

Usage: uv run --no-sync python tools/masslim.py data/ext outputs/phaseB/reach.csv outputs/phaseB/masslim.csv <F146 limits...>
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

D_PC = 1000 / 130.23
DM = 5 * np.log10(D_PC / 10)
C146 = 1.77
AGES = (0.40, 0.45, 0.70)
MJUP = 1 / 1047.57


def atmo(ext, chem):
    rows = []
    for f in glob.glob(os.path.join(ext, "atmo2020", "evolutionary_tracks", f"ATMO_{chem}", "MKO_WISE_IRAC", "*.txt")):
        a = np.loadtxt(f, comments="#")
        rows.append(pd.DataFrame(dict(mass=a[:, 0], age=a[:, 1], teff=a[:, 2], MJ=a[:, 7], MW2=a[:, 13])))
    return pd.concat(rows)


def bobcat(ext):
    base = os.path.join(ext, "bobcat_evol")
    ev = os.path.join(base, "evolution_tables", "evo_tables+0.0", "nc+0.0_co1.0_mass")
    lines = open(ev).read().splitlines()
    rec = []
    for ln in lines:
        p = ln.split()
        if len(p) == 7:
            try:
                rec.append([float(x) for x in p])
            except ValueError:
                pass
    e = pd.DataFrame(rec, columns=["mass", "age", "logL", "teff", "logg", "R", "logI"])
    ft = open(os.path.join(base, "photometry_tables", "flux_table+0.0")).read().splitlines()
    ph = []
    for ln in ft:
        p = ln.split()
        if len(p) > 30:
            try:
                v = [float(x) for x in p]
            except ValueError:
                continue
            ph.append(dict(teff=v[0], logg=v[1], J=v[8], W2=v[-1]))
    ph = pd.DataFrame(ph)
    ph["MJ"] = -2.5 * (ph.J - np.log10(1560e3))
    ph["MW2"] = -2.5 * (ph.W2 - np.log10(171.787e3))
    # interpolate photometry onto evolution points (nearest log g, linear in Teff)
    out = []
    for _, r in e.iterrows():
        g = ph.loc[(ph.logg - r.logg).abs().idxmin(), "logg"]
        sub = ph[ph.logg == g].sort_values("teff")
        if r.teff < sub.teff.min() or r.teff > sub.teff.max():
            continue
        out.append(dict(mass=r.mass, age=r.age, teff=r.teff, MJ=np.interp(r.teff, sub.teff, sub.MJ),
                        MW2=np.interp(r.teff, sub.teff, sub.MW2)))
    return pd.DataFrame(out)


def at_age(m, age):
    res = []
    for mass, g in m.groupby("mass"):
        g = g.sort_values("age")
        if age < g.age.min() or age > g.age.max():
            continue
        res.append(dict(mass=mass, teff=np.interp(age, g.age, g.teff), MJ=np.interp(age, g.age, g.MJ),
                        MW2=np.interp(age, g.age, g.MW2)))
    return pd.DataFrame(res).sort_values("mass")


def main():
    ext, reach, out = sys.argv[1:4]
    lims = [float(x) for x in sys.argv[4:]]
    models = {f"ATMO_{c}": atmo(ext, c) for c in ("CEQ", "NEQ_weak", "NEQ_strong")}
    models["Bobcat"] = bobcat(ext)
    rows = []
    for name, m in models.items():
        for age in AGES:
            t = at_age(m, age)
            t = t[np.isfinite(t.MJ) & (t.MJ > 0)]
            for lim in lims:
                MJlim = lim - C146 - DM
                # MJ decreases with mass: find mass where MJ crosses MJlim
                x = t.sort_values("MJ")
                mass = np.exp(np.interp(MJlim, x.MJ, np.log(x.mass))) if x.MJ.min() < MJlim < x.MJ.max() else np.nan
                teff = np.interp(MJlim, x.MJ, x.teff) if np.isfinite(mass) else np.nan
                rows.append(dict(model=name, age_gyr=age, F146_lim=lim, MJ_lim=round(MJlim, 2),
                                 mass_mjup=round(mass / MJUP, 2) if np.isfinite(mass) else np.nan,
                                 teff=round(teff) if np.isfinite(teff) else np.nan))
    r = pd.DataFrame(rows)
    r.to_csv(out, index=False)
    print(f"d = {D_PC:.3f} pc, DM = {DM:.3f}; F146 - J = {C146}")
    print(r.pivot_table(index=["model", "age_gyr"], columns="F146_lim", values=["mass_mjup", "teff"]).round(1).to_string())
    # sanity: model J - W2 vs MW2 compared with empirical Y dwarfs
    e = pd.read_csv(reach)
    e = e[e.spt >= 29]
    e["MJ"] = e.J_MKO + 5 * np.log10(e.plx_formula / 100)
    e["MW2"] = e.W2 + 5 * np.log10(e.plx_formula / 100)
    print("\nempirical T9-Y (UltracoolSheet): M_J vs M_W2")
    print(e[["name", "spt", "MJ", "MW2"]].dropna().sort_values("MW2").round(2).to_string(index=False))
    for name, m in models.items():
        t = at_age(m, 0.45)
        t = t[(t.teff > 250) & (t.teff < 700)]
        print(f"\n{name} at 0.45 Gyr: Teff, mass(MJup), M_J, M_W2")
        print(t.assign(mass=t.mass / MJUP)[["teff", "mass", "MJ", "MW2"]].round(2).to_string(index=False))


if __name__ == "__main__":
    main()
