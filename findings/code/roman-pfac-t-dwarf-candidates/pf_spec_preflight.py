"""Pre-flight checks for the prism extraction of one candidate (pf/PLAN.md "SPECTRA", amendment S1), run BEFORE any
spectral pixel near the candidate is read. Uses only WCS files, the field models and the catalogues.
Per OK prism detector-exposure hosting the candidate (pf/spec_cov.csv):
 (a) undispersed position (x0, y0) from the exposure's gwcs; nominal trace from the field model of that detector if one
     exists (a, t_blue with the exposure's offset, or the mean offset of the model when the exposure is not in it), else
     the range of the existing models; checks that the trace rows (t_blue - 30 .. t_blue + LEN + 30) and the columns
     x0 + a +- 60 (trace + blank apertures) are on the array (4 .. 4091);
 (b) whether (x0, y0) lies inside the convex hull of the kept field-model stars of that detector (extrapolation check);
 (c) contaminant footprint: the undispersed region whose traces can reach the +-300 x +-350 px tile, i.e.
     x0 +- 320, y0 +- (350 + LEN/2 + 60), sampled every 10 px, mapped to the sky; fraction inside a romancal-1.2.0 skycell
     (the cells of pf/sources.parquet), inside 1.0.x cells only, outside every PFAC skycell (any filter);
 (d) catalogue completeness at the bright end in that footprint: sources with F129 <= 24 in pf/sources.parquet vs.
     F129 detections in the raw per-visit catalogues pf/cat/*.parquet (all versions, all flags) merged at 0.3".
Usage: python -I pf_spec_preflight.py <candidate name> <out.txt> [<field-model folder>, default pf/spec_pilot]"""
import sys, glob, json, re, warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, asdf
from matplotlib.path import Path

name, out = sys.argv[1], sys.argv[2]
MDIR = sys.argv[3] if len(sys.argv) > 3 else "pf/spec_pilot"  # field-model folder
C = pd.read_csv("pf/spec_cov.csv")
E = C[(C.name == name) & (C.element == "prism") & C.on_det].copy()
cand = pd.read_csv("pf/candidates_final.csv").set_index("name").loc[name]
ra_c, de_c = cand.ra, cand.dec
lines = []
P = lambda *a: lines.append(" ".join(str(x) for x in a))

# tangent-plane projection around the candidate (arcsec)
cd = np.cos(np.radians(de_c))
proj = lambda ra, de: np.c_[(np.asarray(ra) - ra_c) * cd * 3600, (np.asarray(de) - de_c) * 3600]

F = pd.read_csv("pf/footers.csv")
F = F[F.s_region.notna()]
polys = {}
for _, r in F.iterrows():
    v = [float(x) for x in re.findall(r"[-\d.]+", r.s_region.split("ICRS")[1])]
    polys.setdefault(r.skycell, (Path(proj(v[0::2], v[1::2])), set()))[1].add(r.romancal)
v12 = {k for k, (p, s) in polys.items() if s == {"1.2.0"}}
v10 = {k for k, (p, s) in polys.items() if "1.2.0" not in s}
mixed = {k for k, (p, s) in polys.items() if "1.2.0" in s and len(s) > 1}
cells_src = set(pd.read_parquet("pf/sources.parquet", columns=["cell"]).cell.unique())
P(f"{name}: RA {ra_c:.6f} Dec {de_c:.6f} F129 {cand.m_f129:.2f}; skycells: {len(v12)} 1.2.0-only, {len(v10)} 1.0.x-only, "
  f"{len(mixed)} mixed; sources.parquet cells {len(cells_src)} (all 1.2.0-only: {cells_src <= v12})")

models = {}
for f in glob.glob(MDIR + "/fm_p*_field_model.json"):
    m = re.search(r"fm_p(\d+)w(\d+)_field_model", f)
    models[(int(m.group(1)), int(m.group(2)))] = (json.load(open(f)), pd.read_csv(f.replace("_model.json", "_stars.csv")))


def evalq(mod, q, x, y, exp):
    best = f"{q}_deg{mod['selected'][q]}" if "selected" in mod else min((k for k in mod["models"] if k.startswith(q + "_deg")), key=lambda k: mod["models"][k]["loo_rms"] if np.isfinite(mod["models"][k]["loo_rms"]) else 9e9)
    mm = mod["models"][best]; c = np.array(mm["coef"]); terms = mm["terms"]
    u, v = (x - 2044) / 2044, (y - 2044) / 2044
    val = {"u": u, "v": v, "uu": u * u, "uv": u * v, "vv": v * v}
    field = sum(c[i] * val[t] for i, t in enumerate(terms) if not t.startswith("off_"))
    offs = {t[4:]: c[i] for i, t in enumerate(terms) if t.startswith("off_")}
    grp = {e: g for g, es in mod.get("groups", {}).items() for e in es}
    key = grp.get(exp, exp)
    off = offs.get(key, np.mean(list(offs.values())))
    return field + off, best, key in offs


S = pd.read_parquet("pf/sources.parquet", columns=["ra", "dec", "f_f129"])
S["m"] = -2.5 * np.log10(S.f_f129.clip(lower=1e-3) * 1e-9 / 3631)
LEN = 200.0
for _, r in E.iterrows():
    prog, det = int(r.program), int(r.det[3:])
    exp = r.key_stem
    wf = f"pf/g1088/w_prism{int(r.exp):04d}_wfi{det:02d}.asdf" if prog == 1088 else f"pf/p1084w/{exp}_wcs.asdf"
    with asdf.open(wf) as af:
        w = af.tree["roman"]["wcs_l2"]
    x0, y0 = w.invert(ra_c, de_c, with_bounding_box=False)
    P(f"\n{exp}  eng_q {r.eng_q}  x0 {x0:.1f} y0 {y0:.1f} (cov table {r.x:.1f} {r.y:.1f})")
    if (prog, det) in models:
        mod, st = models[(prog, det)]
        a, ka, ina = evalq(mod, "a", x0, y0, exp)
        tb, kt, intb = evalq(mod, "t_blue", x0, y0, exp)
        A = [a]; TB = [tb]
        P(f"  model ({prog}, SCA{det}): a {a:.1f} [{ka}], t_blue {tb:.1f} [{kt}]; exposure in model: {ina}")
        G = st[(st.scatter <= 0.6) & (st.frac_rows >= 0.6)].drop_duplicates("star")
        from scipy.spatial import ConvexHull
        pts = G[["x0", "y0"]].values; h = ConvexHull(pts)
        inside = Path(pts[h.vertices]).contains_point((x0, y0))
        dmin = np.sort(np.hypot(pts[:, 0] - x0, pts[:, 1] - y0))[:3]
        P(f"  inside hull of {len(G)} model stars: {inside}; nearest 3 stars at {np.round(dmin).astype(int).tolist()} px")
    else:
        A = [-110.0, -40.0]; TB = [-100.0, -90.0]
        P(f"  no field model for ({prog}, SCA{det}) yet: a assumed in {A}, t_blue in {TB}")
    xs = [x0 + a + s for a in A for s in (-60, 60)]
    ys = [y0 - (t + d) for t in TB for d in (-30, LEN + 30)]
    ok = min(xs) >= 4 and max(xs) <= 4091 and min(ys) >= 4 and max(ys) <= 4091
    P(f"  trace+blanks columns {min(xs):.0f}..{max(xs):.0f}, rows {min(ys):.0f}..{max(ys):.0f}: on array {ok}")
    # contaminant footprint
    gx, gy = np.meshgrid(np.arange(x0 - 320, x0 + 321, 10), np.arange(y0 - 510, y0 + 511, 10))
    ra_g, de_g = w(gx.ravel(), gy.ravel(), with_bounding_box=False)
    q = proj(ra_g, de_g)
    in12 = np.zeros(len(q), bool); in10 = np.zeros(len(q), bool); inany = np.zeros(len(q), bool)
    for k, (p, s) in polys.items():
        h_ = p.contains_points(q)
        inany |= h_
        if k in cells_src: in12 |= h_
        elif "1.2.0" not in s: in10 |= h_
    P(f"  contaminant footprint ({np.ptp(q[:, 0]):.0f}\" x {np.ptp(q[:, 1]):.0f}\"): in sources.parquet cells {in12.mean():.3f}; "
      f"1.0.x-only cells (not in sources.parquet) {(in10 & ~in12).mean():.3f}; outside every PFAC skycell {(~inany).mean():.3f}")
    # bright-end completeness in the footprint
    fp = Path(q.reshape(gy.shape + (2,))[[0, 0, -1, -1], [0, -1, -1, 0]])
    s_in = S[fp.contains_points(proj(S.ra, S.dec))]
    raw = []
    for cell in sorted(polys):
        pth = f"pf/cat/{cell}.parquet"
        if not glob.glob(pth): continue
        if not polys[cell][0].intersects_path(fp): continue
        x = pd.read_parquet(pth, columns=["ra", "dec", "psf_flux", "filter", "image_flags", "romancal"] if False else ["ra", "dec", "psf_flux", "filter", "image_flags"])
        x = x[x["filter"] == "f129"]
        x = x[fp.contains_points(proj(x.ra, x.dec))]
        x["cell"] = cell; raw.append(x)
    if raw:
        R = pd.concat(raw)
        R["m"] = -2.5 * np.log10(R.psf_flux.clip(lower=1e-3) * 1e-9 / 3631)  # psf_flux in nJy? checked below
        R = R[R.m <= 24.5]
        # cluster at 0.3"
        pr = proj(R.ra, R.dec); R["gx"] = np.round(pr[:, 0] / 0.3); R["gy"] = np.round(pr[:, 1] / 0.3)
        U = R.groupby(["gx", "gy"]).agg(ra=("ra", "median"), dec=("dec", "median"), m=("m", "median"), cell=("cell", "first")).reset_index()
        from scipy.spatial import cKDTree
        t = cKDTree(proj(s_in.ra, s_in.dec))
        d, _ = t.query(proj(U.ra, U.dec))
        miss = U[(d > 0.5) & (U.m <= 24)]
        P(f"  bright end: sources.parquet F129 <= 24 in footprint {int((s_in.m <= 24).sum())}; raw F129 (all versions/flags, "
          f"median mag <= 24) {int((U.m <= 24).sum())}; raw not within 0.5\" of sources.parquet: {len(miss)} "
          f"(<= 20 mag: {int((miss.m <= 20).sum())}; in sources.parquet cells: {int(miss.cell.isin(cells_src).sum())})")
        for _, mrow in miss.sort_values("m").head(8).iterrows():
            P(f"    missing: {mrow.ra:.6f} {mrow.dec:.6f} F129~{mrow.m:.2f} cell {mrow.cell}")
open(out, "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
