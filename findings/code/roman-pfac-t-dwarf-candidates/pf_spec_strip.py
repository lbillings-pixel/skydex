"""Catalogue-only listing of the sources whose prism traces can overlap a candidate's own trace (pf/PLAN.md "SPECTRA",
amendment S1 pre-flight; no spectral pixel is read). Per distinct pointing (detector-exposures hosting the candidate,
deduplicated when the undispersed positions agree within 2 px): every pf/sources.parquet source (any band) with
|x - x0| <= 12 px across and |y - y0| <= 230 px along the dispersion in that exposure's gwcs, with its F087-F184
magnitudes; and every raw per-visit detection (pf/cat, all versions, all flags, any filter) in the same strip with no
sources.parquet source within 0.5" (median position and magnitude per filter, 0.3" grid).
Usage: python -I pf_spec_strip.py <candidate name> <out.txt>"""
import sys, glob, warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, asdf
from scipy.spatial import cKDTree

name, out = sys.argv[1], sys.argv[2]
C = pd.read_csv("pf/spec_cov.csv")
E = C[(C.name == name) & (C.element == "prism") & C.on_det]
cand = pd.read_csv("pf/candidates_final.csv").set_index("name").loc[name]
ra_c, de_c = cand.ra, cand.dec
cd = np.cos(np.radians(de_c))
proj = lambda ra, de: np.c_[(np.asarray(ra) - ra_c) * cd * 3600, (np.asarray(de) - de_c) * 3600]
BANDS = ["f087", "f106", "f129", "f158", "f184"]
S = pd.read_parquet("pf/sources.parquet", columns=["sid", "ra", "dec", "cell", "r50_158"] + [f"f_{b}" for b in BANDS])
S = S[(np.abs(S.dec - de_c) < 0.06) & (np.abs((S.ra - ra_c) * cd) < 0.06)].reset_index(drop=True)
for b in BANDS:
    S["m" + b[1:]] = -2.5 * np.log10(S[f"f_{b}"].where(S[f"f_{b}"] > 0) * 1e-9 / 3631)
raw = []
for p in glob.glob("pf/cat/*.parquet"):
    x = pd.read_parquet(p, columns=["ra", "dec", "psf_flux", "filter"])
    x = x[(np.abs(x.dec - de_c) < 0.06) & (np.abs((x.ra - ra_c) * cd) < 0.06)]
    if len(x): x["cell"] = p.split("/")[-1].split("\\")[-1][:-8]; raw.append(x)
R = pd.concat(raw)
R["m"] = -2.5 * np.log10(R.psf_flux.where(R.psf_flux > 0) * 1e-9 / 3631)
pr = proj(R.ra, R.dec); R["gx"] = np.round(pr[:, 0] / 0.3); R["gy"] = np.round(pr[:, 1] / 0.3)
U = R.groupby(["gx", "gy", "filter"]).agg(ra=("ra", "median"), dec=("dec", "median"), m=("m", "median"), n=("m", "size")).reset_index()
d, _ = cKDTree(proj(S.ra, S.dec)).query(proj(U.ra, U.dec))
U = U[d > 0.5]
lines, seen = [], []
for _, r in E.iterrows():
    prog, det = int(r.program), int(r.det[3:])
    wf = f"pf/g1088/w_prism{int(r.exp):04d}_wfi{det:02d}.asdf" if prog == 1088 else f"pf/p1084w/{r.key_stem}_wcs.asdf"
    with asdf.open(wf) as af:
        w = af.tree["roman"]["wcs_l2"]
    x0, y0 = w.invert(ra_c, de_c, with_bounding_box=False)
    tag = f"{prog}-SCA{det}"
    if any(t == tag and abs(x0 - a) < 2 and abs(y0 - b) < 2 for t, a, b in seen):
        lines.append(f"{r.key_stem}: same pointing as an earlier exposure (x0 {x0:.1f} y0 {y0:.1f})"); continue
    seen.append((tag, x0, y0))
    xs, ys = w.invert(S.ra.values, S.dec.values, with_bounding_box=False)
    st = S.assign(dx=xs - x0, dy=ys - y0)
    st = st[(np.abs(st.dx) <= 12) & (np.abs(st.dy) <= 230)].sort_values("m129")
    lines.append(f"\n{r.key_stem} ({tag}): x0 {x0:.1f} y0 {y0:.1f}; {len(st)} catalogue sources in the strip (|dx|<=12, |dy|<=230 px)")
    for _, s in st.iterrows():
        lines.append(f"  sid {s.sid:>7} dx {s.dx:+6.1f} dy {s.dy:+7.1f}  " + " ".join(f"{b.upper()} {s['m' + b[1:]]:5.2f}" for b in BANDS) + f"  r50 {s.r50_158:.2f}")
    xu, yu = w.invert(U.ra.values, U.dec.values, with_bounding_box=False)
    uu = U.assign(dx=xu - x0, dy=yu - y0)
    uu = uu[(np.abs(uu.dx) <= 12) & (np.abs(uu.dy) <= 230)].sort_values("m")
    lines.append(f"  raw detections in the strip with no sources.parquet match within 0.5\": {len(uu)}")
    for _, s in uu.iterrows():
        lines.append(f"    {s['filter']} m {s.m:5.2f} (n {s.n}) dx {s.dx:+6.1f} dy {s.dy:+7.1f}  {s.ra:.6f} {s.dec:.6f}")
open(out, "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
