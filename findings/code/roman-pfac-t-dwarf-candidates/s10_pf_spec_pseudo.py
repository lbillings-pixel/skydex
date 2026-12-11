"""Pseudo-targets for the end-to-end controls (pf/PLAN.md S5): real compact sources on the same detector-exposures as
the candidate, extracted exactly like it. Selection (catalogue and WCS only): pf/sources.parquet, r50_158 <= 0.17", all
five bands, ndet >= 40, 18 <= F129 <= 23, within RMAX arcsec of the candidate, not a final candidate; per exposure of the
list it counts only if its trace +- 60 px and rows t_blue - 40 .. t_red + 40 are on the array (>= 4 px from the edges)
and it lies inside the convex hull of the detector model's kept stars; its trace centre must be >= 30 px across from every
candidate's trace where their rows overlap (all exposures used); and it needs >= 1 exposure in each roll.
Output: CSV (name, F129, colours, exposures). Usage: python -I pf_spec_pseudo.py <candidate> <RMAX"> <out.csv> <npz:wcs:fm> [...]"""
import sys, os, numpy as np, pandas as pd, asdf
from scipy.spatial import ConvexHull
from matplotlib.path import Path
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pf_spec_fm as F

name, RMAX, out = sys.argv[1], float(sys.argv[2]), sys.argv[3]
specs = sys.argv[4:]
ra, de, _ = F.target_coords(name)
cd = np.cos(np.radians(de))
S = pd.read_parquet("pf/sources.parquet")
S = S[(np.abs(S.dec - de) < RMAX / 3600) & (np.abs((S.ra - ra) * cd) < RMAX / 3600)].copy()
for b in F.BANDS: S["m" + b[1:]] = -2.5 * np.log10(S[f"f_{b}"].where(S[f"f_{b}"] > 0) * 1e-9 / 3631)
S = S[(S.r50_158 <= 0.17) & S[[f"m{b[1:]}" for b in F.BANDS]].notna().all(1) & (S.ndet >= 40) & (S.m129 >= 18) & (S.m129 <= float(os.environ.get("PF_PSEUDO_MAX", "23")))]
S = S[np.hypot((S.ra - ra) * cd, S.dec - de) * 3600 <= RMAX]
C = pd.read_csv("pf/candidates_final.csv")
S["name"] = S.cell + "_" + S.sid.astype(str)
S = S[~S.name.isin(C.name)].reset_index(drop=True)
ok_exp = {n: [] for n in S.name}
bad = set()
for spec in specs:
    npz, wcsf, fmf = spec.split(":")
    exp = os.path.basename(npz)[:-4]
    fm = F.FieldModel(fmf)
    st = pd.read_csv(fmf.replace("_model.json", "_stars.csv"))
    st = st[(st.scatter <= 0.6) & (st.frac_rows >= 0.6)].drop_duplicates("ra")
    pts = st[["x0", "y0"]].values; hull = Path(pts[ConvexHull(pts).vertices])
    with asdf.open(wcsf) as af: w = af.tree["roman"]["wcs_l2"]
    x0, y0 = w.invert(S.ra.values, S.dec.values, with_bounding_box=False)
    cx0, cy0 = w.invert(C.ra.values, C.dec.values, with_bounding_box=False)
    L = lambda k: (F.P(fm.lr) - F.P(fm.lb)) / k
    for i, n in enumerate(S.name):
        a, b_, tb, k = (fm(q, x0[i], y0[i], exp) for q in ("a", "b", "t_blue", "k"))
        xt = x0[i] + a; ylo, yhi = y0[i] - (tb + L(k) + 40), y0[i] - (tb - 40)
        if not (xt - 60 >= 4 and xt + 60 <= 4091 and ylo >= 4 and yhi <= 4091): continue
        if not hull.contains_point((x0[i], y0[i])): continue
        # distance from every candidate's trace (where rows overlap)
        for j in range(len(C)):
            ca = fm("a", cx0[j], cy0[j], exp); ctb = fm("t_blue", cx0[j], cy0[j], exp); ck = fm("k", cx0[j], cy0[j], exp)
            clo, chi = cy0[j] - (ctb + L(ck) + 40), cy0[j] - (ctb - 40)
            if min(yhi, chi) > max(ylo, clo) and abs((cx0[j] + ca) - xt) < 30:
                bad.add(n)
        ok_exp[n].append(exp)
rows = []
for i, r in S.iterrows():
    e = ok_exp[r["name"]]
    rolls = {x[2:6] for x in e}
    if r["name"] in bad or rolls != {"1088", "1084"}: continue
    rows.append(dict(name=r["name"], ra=r.ra, dec=r.dec, F129=round(r.m129, 2), F106_F129=round(r.m106 - r.m129, 2), F129_F158=round(r.m129 - r.m158, 2),
                     F087_F129=round(r.m087 - r.m129, 2), r50=round(r.r50_158, 3), sep=round(np.hypot((r.ra - ra) * cd, r.dec - de) * 3600, 1), exps=";".join(e)))
O = pd.DataFrame(rows).sort_values("F129")
O.to_csv(out, index=False)
pd.set_option("display.width", 220)
print(O.drop(columns=["exps"]).to_string(index=False))
print(f"{len(O)} pseudo-targets; exposures per target: {O.exps.str.count(';').add(1).value_counts().sort_index().to_dict()}")
