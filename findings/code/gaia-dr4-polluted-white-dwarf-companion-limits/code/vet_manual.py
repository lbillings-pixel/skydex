"""Manual vetting columns for every detection (K1 known, K4 contamination, K5 DR4 NSS period, K6 perspective, K1b
wide companion), verdict, pre-registered classification and cell membership. Rules (amendments 7 and 9):
  - K4: O'Brien comment mentions contamination/blend, or ipd_frac_multi_peak > 10 -> 'contamination (K4)'.
  - K2a or K3 fail -> 'fails K2a/K3'.
  - curvature: known wide companion (Table A6) supplies >= 50% of the fitted acceleration -> K1b.
  - curvature: perspective acceleration for |v_r| = 100 km/s >= 50% of fitted acceleration -> K6.
  - else 'passes K2-K6'; then class: DD comment -> WD companion; orbit with M(1 sigma upper) < 80 M_J -> substellar
    candidate; else stellar/WD candidate; curvature-only -> mass unconstrained.
  - DR4 NSS stars go through the same rules; K5 (P_dr4 vs P_ours) is reported, not used to reject.
Usage: python vet_manual.py s40"""
import sys

import numpy as np
import pandas as pd

import dr4epoch as de
import search

tag = sys.argv[1]
v = pd.read_csv(f"out/{tag}_vetting.csv", dtype={"source_id": "int64"})
s = pd.read_csv(f"data/{tag}.csv", dtype={"source_id": "int64"}).set_index("source_id")
nm = pd.read_csv("data/noise_model.csv")
wide = pd.read_csv("raw/catalogs/obrien2024_40pc/TableA6_wide_binaries.csv", dtype=str).fillna("")
# matched on WDJ names: some source ids in this csv were stored as floats and lost precision
import os
k5_tb = pd.read_csv("raw/k5/two_body.csv", dtype={"source_id": "int64"}) if os.path.exists("raw/k5/two_body.csv") else None
k5_mo = pd.read_csv("raw/k5/multi.csv", dtype={"source_id": "int64"}) if os.path.exists("raw/k5/multi.csv") else None
rows = []
for r in v.itertuples():
    x = s.loc[r.source_id]
    G = x.phot_g_mean_mag
    sG = float(nm.s_G[(nm.g_lo <= G) & (nm.g_hi > G)].iloc[0]) if ((nm.g_lo <= G) & (nm.g_hi > G)).any() else float(nm.s_G.iloc[-1])
    d, sig, nd = search.prepare(f"data/ep/ep_{r.source_id}.csv", sG)
    p, C, _, c5 = de.wls(de.design5(d), d.w.values, sig)
    z = (d.w.values - de.design5(d) @ p) / sig
    mu = np.hypot(x.pmra, x.pmdec)
    persp = 2 * mu * 100.0 * (x.parallax / 1000 / 206265) / 4.74047  # mas/yr^2 for |v_r| = 100 km/s
    # amendment 7: acceleration fitted for every curvature detection; K6 uses its component along the proper motion
    pc, Cc, _, _ = de.wls(search.design_curv(d), d.w.values, sig)
    ec = np.sqrt(np.diag(Cc))
    u = np.array([x.pmra, x.pmdec]) / mu
    acc = float(np.hypot(pc[5], pc[6])) if r.det_curv else np.nan
    acc_along = float(pc[5] * u[0] + pc[6] * u[1])
    vr_needed = -acc_along * 4.74047 / (2 * mu * (x.parallax / 1000 / 206265))
    # K1b: known wide companion (O'Brien+2024 Table A6): Newtonian acceleration at the projected separation,
    # companion mass 0.6 Msun (WD) or 0.3 Msun (other) -- an upper bound on the projected acceleration
    wb_sep, wb_acc = np.nan, np.nan
    for b in wide.itertuples():
        ids = [b.name_1, b.name_2, b.name_3]
        if x.WDJ_Name in ids:
            k = ids.index(x.WDJ_Name)
            wb_sep = (float(b.projected_separation_1_AU) if b.projected_separation_1_AU else
                      float(b.projected_separation_1_pc) * 206265 if b.projected_separation_1_pc else np.nan)
            if not np.isfinite(wb_sep):
                print("A6 match without separation:", x.WDJ_Name, b.binary_type, b.comment)
                continue
            mc = 0.6 if ("WDWD" in b.binary_type and k < 2) else 0.3
            wb_acc = 4 * np.pi ** 2 * mc / wb_sep ** 2 * x.parallax
    comment = str(x.get("comment", "")) if pd.notna(x.get("comment", np.nan)) else ""
    nss = str(x.nss_types) if pd.notna(x.nss_types) else ""
    dd = "double degenerate" in comment.lower()
    a6 = ";".join(b.binary_type for b in wide.itertuples() if x.WDJ_Name in (b.name_1, b.name_2, b.name_3))
    # amendment 9a: K4 from the O'Brien comment and ipd_frac_multi_peak only
    contam = any(k in comment.lower() for k in ("contamin", "blend")) or (x.ipd_frac_multi_peak > 10)
    # amendment 9b: K5 -- DR4 period (two-body or multiple-orbit) vs ours
    P_dr4 = np.nan
    for tb in (k5_tb, k5_mo):
        if tb is not None and (tb.source_id == r.source_id).any():
            P_dr4 = float(tb[tb.source_id == r.source_id].sort_values("significance", ascending=False).period.iloc[0])
            break
    if contam:
        verdict = "contamination (K4)"
    elif not (r.K2a_pass and r.K3_pass):
        verdict = "fails K2a/K3"
    elif r.det_orb and str(getattr(r, "K2b_pass", "")) == "False":
        verdict = "fails K2b (split halves)"
    elif r.det_curv and np.isfinite(wb_acc) and wb_acc >= 0.5 * acc:
        verdict = "known wide companion can explain (K1b)"
    elif r.det_curv and persp >= 0.5 * acc:
        verdict = "possible perspective (K6)"
    else:
        verdict = "passes K2-K6"
    # pre-registered classification, for those passing; amendment 9c: DD comment -> luminous WD companion
    m_hi = getattr(r, "m_comp_hi_MJ", np.nan)
    if verdict != "passes K2-K6":
        cls = ""
    elif dd:
        cls = "WD companion (DD; dark-companion mass not valid)"
    elif r.det_orb and np.isfinite(m_hi):
        cls = "candidate substellar companion" if m_hi < 80 else "stellar or WD companion candidate"
    else:
        cls = "acceleration only, mass unconstrained"
    a_AU, m_MJ = getattr(r, "a_AU", np.nan), getattr(r, "m_comp_MJ", np.nan)
    in_cells = bool(verdict == "passes K2-K6" and r.det_orb and np.isfinite(m_MJ) and 0.3 <= a_AU < 10 and 1 <= m_MJ < 80)
    rows.append(dict(source_id=r.source_id, name=r.name, SpT=r.SpT, polluted=bool(x.polluted), G=round(G, 2),
                     plx=round(x.parallax, 2), ruwe=x.ruwe, aen=x.astrometric_excess_noise,
                     ipd_multi=x.ipd_frac_multi_peak, n_z5=int(np.sum(np.abs(z) > 5)), n_z10=int(np.sum(np.abs(z) > 10)),
                     persp_100=round(persp, 4), acc=round(acc, 4), acc_along=round(acc_along, 4),
                     acc_across=round(float(-pc[5] * u[1] + pc[6] * u[0]), 4), acc_err=round(float(ec[5:7].mean()), 4),
                     vr_needed=round(vr_needed, 0), wb_sep_AU=wb_sep, wb_acc=round(wb_acc, 4), comment=comment[:70], nss=nss[:60], a6=a6, dd=dd,
                     P_ours=getattr(r, "P", np.nan), P_dr4=P_dr4, K2b_p=getattr(r, "K2b_p", np.nan),
                     a_AU=a_AU, m_MJ=m_MJ, m_hi_MJ=m_hi, verdict=verdict, cls=cls, in_cells=in_cells,
                     in_cells_noDD=bool(in_cells and not dd)))
out = pd.DataFrame(rows)
out.to_csv(f"out/{tag}_vet_manual.csv", index=False)
pd.set_option("display.width", 300)
pd.set_option("display.max_colwidth", 70)
print(out[["name", "SpT", "polluted", "G", "ruwe", "ipd_multi", "nss", "a6", "dd", "P_ours", "P_dr4", "K2b_p", "a_AU",
           "m_MJ", "m_hi_MJ", "verdict", "cls", "in_cells", "in_cells_noDD"]].round(3).to_string())
print(out.verdict.value_counts())
print(out.cls.value_counts())
