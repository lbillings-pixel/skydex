"""Re-score pf_contam_sed.py's galaxy fits with a physical restriction (steelman, 2026-12-11): galaxies with
EW([OIII]) >= 1000 A rest (extreme emission-line galaxies, young starbursts) may not also have a 4000 A break D > 1.5
or A_V > 1. Reads pf/contam_sed_grid.npz and recomputes each candidate's best galaxy chi2 the same way.
Usage: python -I pf_contam_sed_prior.py pf/candidates_final.csv pf/forced4_bands.csv pf/contam_sed_fit.csv"""
import sys
import numpy as np, pandas as pd
Z = np.load("pf/contam_sed_grid.npz"); G, GP = Z["G"], Z["GP"]
phys = ~((GP[:, 4] >= 1000) & ((GP[:, 2] > 1.5) | (GP[:, 3] > 1)))
G, GP = G[phys], GP[phys]
Cn = pd.read_csv(sys.argv[1]); B = pd.read_csv(sys.argv[2]); F = pd.read_csv(sys.argv[3]).set_index("name")
e = (B.set_index(["name", "filter"]).err / B.set_index(["name", "filter"]).flux * 1.0857)
rows = []
for r in Cn.itertuples():
    obs = np.array([r.c129_158, r.c158_184, r.c106_129, r.c087_129])
    sg = np.hypot(np.array([np.hypot(e[(r.name, "f129")], e[(r.name, "f158")]), np.hypot(e[(r.name, "f158")], e[(r.name, "f184")]),
                            np.hypot(e.get((r.name, "f106"), 0.1), e[(r.name, "f129")]), np.hypot(e.get((r.name, "f087"), 0.1), e[(r.name, "f129")])]), 0.05)
    chi = (((G[:, :3] - obs[:3]) / sg[:3]) ** 2).sum(1)
    if r.c087_129_kind == "measured":
        chi += ((G[:, 3] - obs[3]) / sg[3]) ** 2
    elif r.c087_129_kind == "lower limit":
        chi += np.where(G[:, 3] < obs[3], ((obs[3] - G[:, 3]) / 0.1) ** 2, 0)
    i = int(np.argmin(chi)); gp = GP[i]
    rows.append(dict(tier=r.tier, name=r.name, chi2_T=F.loc[r.name, "chi2_T"], chi2_gal_any=F.loc[r.name, "chi2_gal"], chi2_gal_phys=round(chi[i], 1),
                     best=f"z {gp[0]:.2f} beta {gp[1]:+.2f} D {gp[2]:.1f} Av {gp[3]:.1f} E {gp[4]:.0f} r {gp[5]:.1f}"))
O = pd.DataFrame(rows); pd.set_option("display.width", 200)
print(f"physical subset: {int(phys.sum())} of {len(phys)} galaxy models"); print(O.to_string(index=False))
for t in ("A", "B", "C"):
    x = O[O.tier == t]; dd = x.chi2_gal_phys - x.chi2_T
    print(f"tier {t}: physical-galaxy chi2 - T chi2: median {np.median(dd):+.1f}, min {dd.min():+.1f}; n with difference < 4: {int((dd < 4).sum())} of {len(x)}")
O.to_csv("pf/contam_sed_prior.csv", index=False)
