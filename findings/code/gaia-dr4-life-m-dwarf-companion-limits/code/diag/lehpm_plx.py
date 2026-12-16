"""Final review r8: the parallax that the vetting orbit fit of LEHPM 3115 itself solves for (design_orbit has a
parallax column), against the DR4 catalogue and the published 57.5 mas (Finch et al. 2018). Same functions as vet_C.py
(prepare, era sigma, polish, wls). Writes diag/lehpm_plx.csv."""
import numpy as np, pandas as pd
import dr4epoch as de, search as S, search_c as SC, vet_C as V
rows = []
for sid, name, P0 in ((4749451668589721216, "LEHPM 3115", 98.767), (4095396422225930624, "G 154-43", 52.33)):
    t = pd.read_csv("data/targets.csv").set_index("source_id").loc[sid]
    d, sig, _ = S.prepare(f"data/ep/ep_{sid}.csv", 0.0)
    sig = SC.era_sigma(d, sig, t.phot_g_mean_mag)
    p5, cov5, _, c5 = de.wls(de.design5(d), d.w.values, sig)
    P, e, tp = V.polish(d, sig, P0)
    p, cov, _, c = de.wls(de.design_orbit(d, P, e, tp), d.w.values, sig)
    s = max(1.0, np.sqrt(c / (len(d) - 12)))
    a0 = de.thiele_innes_to_campbell(*p[5:9])[0]
    rows.append(dict(source_id=sid, name=name, n=len(d), P=P, e=e, a0_mas=a0, chi2_orbit=c, plx_5p=p5[2], plx_orbit=p[2],
                     plx_orbit_err_scaled=np.sqrt(cov[2, 2]) * s, plx_dr4=t.parallax, dist_st_value=t.dist_st_value,
                     m_host=t.m_host))
o = pd.DataFrame(rows); o.to_csv("diag/lehpm_plx.csv", index=False); print(o.round(3).to_string())
