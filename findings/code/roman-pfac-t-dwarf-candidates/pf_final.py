"""Final PFAC T-dwarf candidate table: stage-2 automatic passes (pf_stage2.py) minus the visual / any-band vetoes
(pf/stage2_visual.csv), joined with typing (pf_type.py; distance range = envelope over the subtype range, incl. the A9
flux-scale term), each candidate's own F158 r50 +- se (pf_r50.py) and, at F158 < 25 only, the population size test
(pf_size.py). Tiers (revised 2026-12-11 after review; the F158 = 25 boundary, the 0.115-0.135" window and P_point were
chosen after the size histograms and candidate values had been seen):
  A  F158 < 25: the stellar r50 ridge is distinct from galaxies at these magnitudes; all are inside it (P_point >= 0.44)
  B  F158 >= 25 with F087 data: colours pass all five bands; size cannot separate stars from compact galaxies here
  C  no F087 pixels (outside the single F087 visit): four-band candidates
Also writes the left-out list (<out>_leftout.csv). Usage (7 arguments):
python -I pf_final.py pf/stage2.csv pf/stage2_visual.csv <type.csv> pf/size_survivors.csv pf/r50_cand.csv pf/leftout_q5.txt <out.csv>"""
import sys
import numpy as np, pandas as pd

if len(sys.argv) != 8:
    sys.exit(__doc__)
O, Vv, T, Z, R50 = (pd.read_csv(sys.argv[i]) for i in range(1, 6))
Q5 = pd.read_csv(sys.argv[6], sep=r"\s+", skiprows=1)
outf = sys.argv[7]
P = O[O.pass_auto].copy()
veto = Vv[Vv.visual_veto.notna() & (Vv.visual_veto.astype(str).str.len() > 0)]
P = P[~P.name.isin(veto.name)]
P = P.merge(T[["name", "best", "spt_range", "chi2", "d_pc", "d_lo", "d_hi", "Z_pc"]], on="name", how="left")
P = P.merge(Z[["name", "m_f158", "P_point"]].rename(columns={"m_f158": "m_f158_cat"}), on="name", how="left")
P = P.merge(R50[["name", "r50_med", "r50_se"]], on="name", how="left")
P = P.merge(Vv[Vv.visual_veto.isna()][["name", "note"]], on="name", how="left")


def spt(rg):
    return "-".join("MLT"[int(float(v)) // 10 - 1] + str(int(float(v)) % 10) for v in str(rg).split("-"))


P["type_range"] = P.spt_range.map(spt)
P["tier"] = np.where(P["flags"].fillna("").str.contains("no F087"), "C", np.where(P.m_f158_cat < 25, "A", "B"))
P.loc[P.tier != "A", "P_point"] = np.nan
P = P.sort_values(["tier", "m_f129"])
cols = ["tier", "name", "ra", "dec", "m_f129", "m_f158_cat", "c129_158", "c158_184", "c106_129", "c087_129", "c087_129_kind",
        "best", "type_range", "chi2", "d_pc", "d_lo", "d_hi", "Z_pc", "r50_med", "r50_se", "P_point", "note"]
P[cols].to_csv(outf, index=False)
pd.set_option("display.width", 260)
print(P[cols[:-1]].round(3).to_string(index=False))
print("\ntiers:", P.tier.value_counts().sort_index().to_dict(), "total", len(P))

# left out, with the reason (count trail: frozen procedure as first coded 29 automatic passes - 1154 visual veto = 28;
# post-review: 1184 fails F087 once its F087 pixels are used; 5271 veto (b) in any band -> 26)
L = []
for r in veto.itertuples():
    L.append(dict(name=r.name, stage="stage 2", reason=("visual veto (c)" if r.visual_veto == "c" else
             "veto (b) in any band; its 0.27\" neighbour is F087-only, which would make it bluer, so a conservative removal")))
F = O[~O.pass_auto].copy()
for r in F.itertuples():
    rs = str(r.reasons)
    only087 = all(s.startswith("F087-F129") for s in rs.split("; ") if s)
    lim = "lower limit" in rs
    L.append(dict(name=r.name, stage="stage 2", reason=("F087 rule only, non-constraining 2-sigma limit" if only087 and lim else
                  "F087 rule only (measured)" if only087 else "failed: " + rs[:160])))
for r in Q5.itertuples():
    L.append(dict(name=f"{r.cell}_{r.sid}", stage="stage 1", reason=f"fails only Q5 constancy; F158 {r.m_f158:.2f}, r50 {r.r50_158:.3f}"))
L.append(dict(name="(80 sky cells)", stage="data", reason="romancal 1.0.x cells not searched (A9): 0.11-0.25 mag calibration offset"))
pd.DataFrame(L).to_csv(outf.replace(".csv", "_leftout.csv"), index=False)
print("left-out list:", len(L), "rows ->", outf.replace(".csv", "_leftout.csv"))
